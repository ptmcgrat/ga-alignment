#!/usr/bin/env python3
"""Fig. 6A, after Quah et al. 2025: variant sites per kbp of gene feature, observed against random placement, for SVs,
indels, SNVs and MNPs, with minigraph's bubbles as a calibration of the SV row (spec section 5, item 8; zip 026).

Inputs: the reference's RefSeq annotation (annotation.gff3.gz beside the reference FASTA named in the run's seqfile, or
--annotation); the newest landscape tables holding sites.tsv.gz (every counted site with its span and kinds); minigraph's
bubbles from `gfatools bubble` on <run>.sv.unzipped.gfa.gz (--bubbles; rows with at least 2 paths); the forward PAFs of
the genome-wide genomes (pairwise/<version>/manifest.tsv, --preset). Writes graph/<version>/<run>/genes/<stamp>/:
feature_density.tsv, callable.tsv, summary.md, fig6a_feature_density and fig6a_bars (PNG and PDF).

Features, from the mRNAs of protein-coding genes (every isoform): coding exon (CDS), 5' UTR and 3' UTR (exon outside the
CDS, by strand), intron, 2 kb upstream and downstream (by strand), intergenic; each base takes the first class covering
it in that order (Quah et al.'s hierarchy). Callable bases: covered by primary alignments of at least --min-called
genome-wide genomes. A site counts when its start is callable.
- SV units and minigraph bubbles are placed by their span: each takes the highest class its span touches (Quah et al.'s
  intersection rule). Observed interval: --rounds shifts of every span by up to +-1 kb (Quah et al.); expected: --rounds
  placements of the same spans uniformly over callable bases.
- SNVs, indels and MNPs are placed at their start. Observed interval: Poisson; expected: exact for uniform placement
  (sites x the feature's share of callable bases), with its binomial interval.
Read-only on its inputs; dry run by default; --go writes the folder.
"""
import argparse
import collections
import datetime
import gzip
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
CLASSES = ("exon", "5UTR", "3UTR", "intron", "upstream", "downstream", "intergenic")
LABELS = ("coding exon", "5' UTR", "3' UTR", "intron", "upstream", "downstream", "intergenic")
KINDS = ("sv", "minigraph", "indel", "snv", "mnp")
SPANS = ("sv", "minigraph")
KIND_LABELS = {"sv": "SV units", "minigraph": "minigraph bubbles", "indel": "indels", "snv": "SNVs", "mnp": "MNPs"}


def gene_features(gff, flank=2000):
    genes, mrna = {}, {}
    exons, cds = collections.defaultdict(list), collections.defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            s, e = int(f[3]) - 1, int(f[4])
            if f[2] == "gene":
                genes[attrs.get("ID")] = attrs.get("gene_biotype", "")
            elif f[2] == "mRNA":
                mrna[attrs.get("ID")] = (f[0], s, e, f[6], attrs.get("Parent"))
            elif f[2] == "exon" and "Parent" in attrs:
                exons[attrs["Parent"]].append((s, e))
            elif f[2] == "CDS" and "Parent" in attrs:
                cds[attrs["Parent"]].append((s, e))
    feats = {c: collections.defaultdict(list) for c in CLASSES[:-1]}
    used = 0
    for mid, (chrom, s, e, strand, gid) in mrna.items():
        if genes.get(gid) != "protein_coding":
            continue
        used += 1
        ex, cd = sorted(exons.get(mid, [])), sorted(cds.get(mid, []))
        feats["exon"][chrom].extend(cd)
        if cd:
            cs, ce = cd[0][0], cd[-1][1]
            for a, b in ex:
                if a < cs:
                    feats["5UTR" if strand == "+" else "3UTR"][chrom].append((a, min(b, cs)))
                if b > ce:
                    feats["3UTR" if strand == "+" else "5UTR"][chrom].append((max(a, ce), b))
        for (a1, b1), (a2, b2) in zip(ex, ex[1:]):
            if a2 > b1:
                feats["intron"][chrom].append((b1, a2))
        up, down = ((max(0, s - flank), s), (e, e + flank)) if strand != "-" else ((e, e + flank), (max(0, s - flank), s))
        feats["upstream"][chrom].append(up)
        feats["downstream"][chrom].append(down)
    return feats, used


def paint(feats, chrom):
    """Class-homogeneous segments [(start, end, class index)] covering the chromosome from 0, by Quah's hierarchy."""
    events = []
    for k, c in enumerate(CLASSES[:-1]):
        for a, b in feats[c].get(chrom, []):
            if b > a:
                events += [(a, 1, k), (b, -1, k)]
    events.sort()
    counts, segs, last, i = [0] * (len(CLASSES) - 1), [], 0, 0
    while i < len(events):
        x = events[i][0]
        if x > last:
            segs.append((last, x, next((k for k, n in enumerate(counts) if n > 0), len(CLASSES) - 1)))
            last = x
        while i < len(events) and events[i][0] == x:
            counts[events[i][2]] += events[i][1]
            i += 1
    segs.append((last, 1 << 62, len(CLASSES) - 1))
    return segs


def callable_mask(pafs, min_called):
    """{chrom: [(start, end)]} covered by primary alignments of at least min_called of the given PAFs."""
    events = collections.defaultdict(list)
    for path in pafs:
        per = collections.defaultdict(list)
        with open(path) as fh:
            for line in fh:
                if "tp:A:P" not in line:
                    continue
                f = line.split("\t", 9)
                per[f[5]].append((int(f[7]), int(f[8])))
        for chrom, ivs in per.items():
            ivs.sort()
            cs, ce = ivs[0]
            for a, b in ivs[1:]:
                if a > ce:
                    events[chrom] += [(cs, 1), (ce, -1)]
                    cs, ce = a, b
                else:
                    ce = max(ce, b)
            events[chrom] += [(cs, 1), (ce, -1)]
    mask = {}
    for chrom, ev in events.items():
        ev.sort()
        depth, out, start = 0, [], None
        for x, d in ev:
            depth += d
            if depth >= min_called and start is None:
                start = x
            elif depth < min_called and start is not None:
                if x > start:
                    out.append((start, x))
                start = None
        mask[chrom] = out
    return mask


def pieces(segs, ivs):
    """Callable, class-homogeneous pieces of one chromosome: (starts, ends, classes)."""
    st, en, cl, j = [], [], [], 0
    for a, b in ivs:
        while segs[j][1] <= a:
            j += 1
        k = j
        while k < len(segs) and segs[k][0] < b:
            s, e = max(a, segs[k][0]), min(b, segs[k][1])
            if e > s:
                st.append(s), en.append(e), cl.append(segs[k][2])
            k += 1
    return st, en, cl


class Chrom:
    """One chromosome's painted segments (for spans: range minimum over a sparse table) and callable pieces."""

    def __init__(self, np, segs, ivs):
        self.np = np
        self.seg_start = np.array([s[0] for s in segs], dtype=np.int64)
        cls = np.array([s[2] for s in segs], dtype=np.int8)
        self.table = [cls]
        j = 1
        while (1 << j) <= len(cls):
            prev, half = self.table[-1], 1 << (j - 1)
            self.table.append(np.minimum(prev[:-half], prev[half:]))
            j += 1
        st, en, cl = pieces(segs, ivs)
        self.st, self.en, self.cl = np.array(st, dtype=np.int64), np.array(en, dtype=np.int64), np.array(cl, dtype=np.int8)

    def callable_class(self, pos):
        np = self.np
        if not len(self.st):
            return np.full(len(pos), -1)
        i = np.searchsorted(self.st, pos, side="right") - 1
        ok = (i >= 0) & (pos < self.en[np.clip(i, 0, len(self.en) - 1)])
        return np.where(ok, self.cl[np.clip(i, 0, len(self.cl) - 1)], -1)

    def span_class(self, start, end):
        """The highest class (lowest index) touched by [start, end); -1 where the start is not callable."""
        np = self.np
        start = np.maximum(start, 0)
        lo = np.searchsorted(self.seg_start, start, side="right") - 1
        hi = np.searchsorted(self.seg_start, np.maximum(end - 1, start), side="right") - 1
        k = np.floor(np.log2(hi - lo + 1)).astype(np.int64)
        out = np.empty(len(lo), dtype=np.int8)
        for kk in np.unique(k):
            m = k == kk
            t = self.table[kk]
            out[m] = np.minimum(t[lo[m]], t[hi[m] - (1 << int(kk)) + 1])
        return np.where(self.callable_class(start) >= 0, out, -1)


def read_sites(np, path, bubbles):
    """{kind: {chrom: (starts, ends)}} for the four kinds and minigraph's bubbles."""
    raw = {k: collections.defaultdict(list) for k in KINDS}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#" or line.startswith("chrom\t"):
                continue
            c, s, e, kinds = line.rstrip("\n").split("\t")
            for k in kinds.split(","):
                raw[k][c].append((int(s), int(e)))
    total_bubbles = 0
    if bubbles is not None:
        with open(bubbles) as fh:
            for line in fh:
                f = line.split("\t", 6)
                if len(f) < 5 or int(f[4]) < 2:
                    continue
                total_bubbles += 1
                raw["minigraph"][f[0].split("#")[2] if f[0].count("#") >= 2 else f[0]].append((int(f[1]), int(f[2])))
    out = {}
    for k, per in raw.items():
        out[k] = {c: (np.array([a for a, _ in v], dtype=np.int64), np.array([b for _, b in v], dtype=np.int64)) for c, v in per.items()}
    return out, total_bubbles


def analyse(np, chroms, sites, rounds, seed):
    rng = np.random.default_rng(seed)
    n = len(CLASSES)
    length = np.zeros(n)
    for ch in chroms.values():
        np.add.at(length, ch.cl.astype(np.int64), ch.en - ch.st)
    total_len = length.sum()
    names = list(chroms)
    gst = np.concatenate([chroms[c].st for c in names])
    gle = np.concatenate([chroms[c].en - chroms[c].st for c in names])
    gch = np.concatenate([np.full(len(chroms[c].st), i) for i, c in enumerate(names)])
    cum = np.cumsum(gle)
    res = {}
    for kind in KINDS:
        per = sites.get(kind, {})
        obs = np.zeros(n)
        kept = []
        for c, (s, e) in per.items():
            if c not in chroms or not len(s):
                continue
            cls = chroms[c].span_class(s, e) if kind in SPANS else chroms[c].callable_class(s)
            np.add.at(obs, cls[cls >= 0].astype(np.int64), 1)
            kept.append((c, s[cls >= 0], e[cls >= 0]))
        total = int(obs.sum())
        row = {"length": length, "obs": obs, "total": total, "all": sum(len(s) for s, _ in per.values())}
        if kind in SPANS and total:
            lens = np.concatenate([e - s for _, s, e in kept])
            jit, exp = [], []
            for _ in range(rounds):
                counts = np.zeros(n)
                for c, s, e in kept:
                    shift = rng.integers(-1000, 1001, len(s))
                    cls = chroms[c].span_class(s + shift, e + shift)
                    np.add.at(counts, cls[cls >= 0].astype(np.int64), 1)
                jit.append(counts)
                g = rng.integers(0, cum[-1], total)
                j = np.searchsorted(cum, g, side="right")
                starts = gst[j] + (g - (cum[j] - gle[j]))
                counts = np.zeros(n)
                for i, c in enumerate(names):
                    m = gch[j] == i
                    if m.any():
                        cls = chroms[c].span_class(starts[m], starts[m] + lens[m])
                        np.add.at(counts, cls[cls >= 0].astype(np.int64), 1)
                exp.append(counts)
            row["obs_lo"], row["obs_hi"] = np.percentile(jit, 2.5, axis=0), np.percentile(jit, 97.5, axis=0)
            exp = np.array(exp)
            row["exp"], row["exp_lo"], row["exp_hi"] = exp.mean(axis=0), np.percentile(exp, 2.5, axis=0), np.percentile(exp, 97.5, axis=0)
            row["method"] = "observed: shifts of +-1 kb; expected: random placement of the spans ({} rounds)".format(rounds)
        else:
            p = length / max(total_len, 1)
            sd = np.sqrt(total * p * (1 - p))
            row["obs_lo"], row["obs_hi"] = np.maximum(obs - 1.96 * np.sqrt(obs), 0), obs + 1.96 * np.sqrt(obs)
            row["exp"], row["exp_lo"], row["exp_hi"] = total * p, np.maximum(total * p - 1.96 * sd, 0), total * p + 1.96 * sd
            row["method"] = "observed: Poisson; expected: exact for uniform placement (binomial interval)"
        res[kind] = row
    return res, total_len


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--pairwise-version", default="PW_v1")
    p.add_argument("--preset", default="asm5")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--annotation", type=Path)
    p.add_argument("--bubbles", type=Path, help="gfatools bubble output (default: minigraph_bubbles/<run>.sv.unzipped.bubble.txt)")
    p.add_argument("--exclude", action="append", default=None, help="left out of the callable count (default: YH_LG10Y)")
    p.add_argument("--min-called", type=int, default=20)
    p.add_argument("--rounds", type=int, default=100)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    scratch = Path(args.scratch).expanduser()
    folder = scratch / "graph" / args.version / args.run
    seq = [line.split("\t") for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    annotation = args.annotation or Path(seq[0][1]).parent / "annotation.gff3.gz"
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    wide = {s for s, _ in seq[1:] if s not in exclude}
    found = sorted((folder / "landscape").glob("*/sites.tsv.gz"))
    bubbles = args.bubbles or folder / "minigraph_bubbles" / "{}.sv.unzipped.bubble.txt".format(args.run)
    pw = scratch / "pairwise" / args.pairwise_version
    pafs = [pw / m["paf"] for m in pafkit.read_manifest(pw) if m["direction"] == "forward" and m["preset"] == args.preset
            and m["query_id"] in wide and m["exit_status"] == "0"] if (pw / "manifest.tsv").exists() else []
    if not annotation.exists() or not found or not bubbles.exists() or len(pafs) != len(wide):
        raise SystemExit("missing input: annotation {} ({}); landscape tables with sites.tsv.gz: {} (run summarize_landscape.py "
                         "from zip 026 first); minigraph bubbles {} ({}); PAFs {} of {}".format(
                             annotation, annotation.exists(), len(found), bubbles, bubbles.exists(), len(pafs), len(wide)))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "genes" / stamp
    print("feature_density.py: {}; {}; {}; {} PAFs -> {}".format(annotation, found[-1], bubbles, len(pafs), out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    import numpy as np
    feats, used = gene_features(annotation)
    mask = callable_mask(pafs, args.min_called)
    chroms = {c: Chrom(np, paint(feats, c), ivs) for c, ivs in mask.items() if ivs}
    sites, total_bubbles = read_sites(np, found[-1], bubbles)
    res, total_len = analyse(np, chroms, sites, args.rounds, args.seed)
    out.mkdir(parents=True)
    rows = []
    for kind in KINDS:
        r = res[kind]
        for k, c in enumerate(CLASSES):
            kb = max(r["length"][k], 1) / 1000
            rows.append({"kind": kind, "feature": c, "callable_bp": int(r["length"][k]), "sites": int(r["obs"][k]),
                         "observed_per_kbp": "{:.4f}".format(r["obs"][k] / kb), "observed_low": "{:.4f}".format(r["obs_lo"][k] / kb),
                         "observed_high": "{:.4f}".format(r["obs_hi"][k] / kb), "expected_per_kbp": "{:.4f}".format(r["exp"][k] / kb),
                         "expected_low": "{:.4f}".format(r["exp_lo"][k] / kb), "expected_high": "{:.4f}".format(r["exp_hi"][k] / kb),
                         "observed_over_expected": "{:.3f}".format(r["obs"][k] / r["exp"][k]) if r["exp"][k] else "NA"})
    pafkit.write_tsv(out / "feature_density.tsv", list(rows[0]), rows)
    pafkit.write_tsv(out / "callable.tsv", ["chrom", "callable_bp"], [{"chrom": c, "callable_bp": sum(b - a for a, b in v)} for c, v in sorted(mask.items())])
    lines = ["# Fig. 6A tables", "", "- annotation: {}; protein-coding mRNAs used: {:,}".format(annotation, used),
             "- callable bases (>= {} of {} genomes): {:,}".format(args.min_called, len(wide), int(total_len)),
             "- minigraph bubbles with 2 or more paths: {:,} (gfatools bubble on {})".format(total_bubbles, bubbles.name)]
    for kind in KINDS:
        r = res[kind]
        lines.append("- {}: {:,} of {:,} at callable positions, {:.4f} per kbp; {}".format(
            KIND_LABELS[kind], r["total"], r["all"], r["total"] / max(total_len, 1) * 1000, r["method"]))
    lines.append("- genes overlapping transposable elements are not filtered (that waits for the final repeat annotation)")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x = np.arange(len(CLASSES))
        colours = {"sv": "#2166ac", "minigraph": "#67a9cf", "indel": "#b2182b", "snv": "#1b7837", "mnp": "#762a83"}
        fig, ax = plt.subplots(figsize=(8.5, 4.8))
        for i, kind in enumerate(KINDS):
            r = res[kind]
            if not r["total"]:
                continue
            ratio = r["obs"] / np.maximum(r["exp"], 1e-9)
            lo, hi = r["obs_lo"] / np.maximum(r["exp"], 1e-9), r["obs_hi"] / np.maximum(r["exp"], 1e-9)
            xs = x + (i - 2) * 0.09
            ax.errorbar(xs, ratio, yerr=[np.clip(ratio - lo, 0, None), np.clip(hi - ratio, 0, None)], fmt="o",
                        ls="--" if kind == "minigraph" else "-", color=colours[kind], ms=5, capsize=2, label=KIND_LABELS[kind])
        ax.axhline(1, color="grey", lw=0.8)
        ax.set_yscale("log", base=2)
        ax.set_xticks(x, LABELS, rotation=30)
        ax.set_ylabel("observed / expected sites")
        ax.legend(fontsize=8, ncol=2)
        ax.spines[["top", "right"]].set_visible(False)
        for ext in ("png", "pdf"):
            fig.savefig(out / "fig6a_feature_density.{}".format(ext), dpi=300, bbox_inches="tight")
        fig, axes = plt.subplots(1, len(KINDS), figsize=(4.2 * len(KINDS), 4.2))
        for ax, kind in zip(axes, KINDS):
            r = res[kind]
            kb = np.maximum(r["length"], 1) / 1000
            o, e = r["obs"] / kb, r["exp"] / kb
            ax.bar(x - 0.2, o, 0.4, yerr=[np.clip(o - r["obs_lo"] / kb, 0, None), np.clip(r["obs_hi"] / kb - o, 0, None)], color="#4393c3", capsize=2, label="observed")
            ax.bar(x + 0.2, e, 0.4, yerr=[np.clip(e - r["exp_lo"] / kb, 0, None), np.clip(r["exp_hi"] / kb - e, 0, None)], color="#f4a582", capsize=2, label="expected")
            ax.set_xticks(x, LABELS, rotation=45, fontsize=7)
            ax.set_title(KIND_LABELS[kind], fontsize=9)
            ax.set_ylabel("sites per kbp of callable feature", fontsize=8)
            ax.spines[["top", "right"]].set_visible(False)
        axes[0].legend(fontsize=7)
        for ext in ("png", "pdf"):
            fig.savefig(out / "fig6a_bars.{}".format(ext), dpi=300, bbox_inches="tight")
    except ImportError:
        pass
    print((out / "summary.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
