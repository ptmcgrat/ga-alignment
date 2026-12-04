#!/usr/bin/env python3
"""Fig. 6A, after Quah et al. 2025: SV bubbles per kbp of gene feature, observed against random placement (spec section
5, item 8).

Inputs: the reference's RefSeq annotation (annotation.gff3.gz beside the reference FASTA named in the run's seqfile, or
--annotation); the newest landscape tables' sv_sites.tsv.gz (the SV units holding an SV allele); the forward PAFs of the
genome-wide genomes (pairwise/<version>/manifest.tsv, --preset). Writes graph/<version>/<run>/genes/<stamp>/:
feature_density.tsv, callable.tsv, summary.md, and fig6a_feature_density (PNG and PDF).

Features, from the mRNAs of protein-coding genes (every isoform): coding exon (CDS), 5' UTR and 3' UTR (exon outside the
CDS, by strand), intron (between exons), upstream and downstream (2 kb beyond the mRNA, by strand), intergenic (the
rest). Each base takes the first class covering it in that order, Quah et al.'s hierarchy. Only callable bases count:
those covered by primary alignments of at least --min-called genome-wide genomes. A bubble sits at its POS.
Observed: bubbles per kbp of callable feature, with a 95% interval from --rounds shifts of every bubble by up to
+-1 kb. Expected: --rounds placements of as many bubbles, uniformly over callable bases (95% interval and mean).
Read-only on its inputs; dry run by default; --go writes the folder.
"""
import argparse
import collections
import datetime
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
CLASSES = ("exon", "5UTR", "3UTR", "intron", "upstream", "downstream", "intergenic")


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
    counts, segs, last = [0] * (len(CLASSES) - 1), [], 0
    i = 0
    while i < len(events):
        x = events[i][0]
        if x > last:
            cls = next((k for k, n in enumerate(counts) if n > 0), len(CLASSES) - 1)
            segs.append((last, x, cls))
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


def pieces(feats, mask):
    """Callable, class-homogeneous pieces per chromosome: (starts, ends, classes), as lists."""
    out = {}
    for chrom, ivs in mask.items():
        segs = paint(feats, chrom)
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
        out[chrom] = (st, en, cl)
    return out


def classify(np, piece, pos):
    st, en, cl = piece
    i = np.searchsorted(st, pos, side="right") - 1
    ok = (i >= 0) & (pos < en[np.clip(i, 0, len(en) - 1)])
    return np.where(ok, cl[np.clip(i, 0, len(cl) - 1)], -1)


def analyse(np, feats, mask, bubbles, rounds, seed):
    rng = np.random.default_rng(seed)
    arr = {c: tuple(np.array(x) for x in p) for c, p in pieces(feats, mask).items() if p[0]}
    length = np.zeros(len(CLASSES))
    for st, en, cl in arr.values():
        np.add.at(length, cl, en - st)
    def counts(posmap):
        n = np.zeros(len(CLASSES))
        for chrom, pos in posmap.items():
            if chrom in arr:
                c = classify(np, arr[chrom], pos)
                np.add.at(n, c[c >= 0], 1)
        return n
    obs = counts(bubbles)
    total = int(obs.sum())
    jit = np.array([counts({c: p + rng.integers(-1000, 1001, len(p)) for c, p in bubbles.items()}) for _ in range(rounds)])
    gst = np.concatenate([a[0] for a in arr.values()])
    gle = np.concatenate([a[1] - a[0] for a in arr.values()])
    gcl = np.concatenate([a[2] for a in arr.values()])
    cum = np.cumsum(gle)
    exp = []
    for _ in range(rounds):
        j = np.searchsorted(cum, rng.integers(0, cum[-1], total), side="right")
        exp.append(np.bincount(gcl[j], minlength=len(CLASSES)))
    return length, obs, jit, np.array(exp, dtype=float), total


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--pairwise-version", default="PW_v1")
    p.add_argument("--preset", default="asm5")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--annotation", type=Path)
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
    reference, ref_fasta = seq[0][0], Path(seq[0][1])
    annotation = args.annotation or ref_fasta.parent / "annotation.gff3.gz"
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    wide = {s for s, _ in seq[1:] if s not in exclude}
    found = sorted(x for x in (folder / "landscape").glob("*/sv_sites.tsv.gz"))
    pw = scratch / "pairwise" / args.pairwise_version
    pafs = [pw / m["paf"] for m in pafkit.read_manifest(pw) if m["direction"] == "forward" and m["preset"] == args.preset
            and m["query_id"] in wide and m["exit_status"] == "0"] if (pw / "manifest.tsv").exists() else []
    if not annotation.exists() or not found or len(pafs) != len(wide):
        raise SystemExit("missing input: annotation {} ({}), landscape tables ({}), PAFs {} of {}".format(
            annotation, annotation.exists(), len(found), len(pafs), len(wide)))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "genes" / stamp
    print("feature_density.py: {} with {} and {} PAFs -> {}".format(annotation, found[-1], len(pafs), out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    import numpy as np
    feats, used = gene_features(annotation)
    mask = callable_mask(pafs, args.min_called)
    bubbles = collections.defaultdict(list)
    with gzip.open(found[-1], "rt") as fh:
        fh.readline(), fh.readline()
        for line in fh:
            f = line.split("\t")
            bubbles[f[0]].append(int(f[1]) - 1)
    bubbles = {c: np.array(v) for c, v in bubbles.items()}
    length, obs, jit, exp, total = analyse(np, feats, mask, bubbles, args.rounds, args.seed)
    out.mkdir(parents=True)
    rows = []
    for k, c in enumerate(CLASSES):
        kb = max(length[k], 1) / 1000
        jl, jh = np.percentile(jit[:, k] / kb, [2.5, 97.5])
        el, eh = np.percentile(exp[:, k] / kb, [2.5, 97.5])
        rows.append({"feature": c, "callable_bp": int(length[k]), "bubbles": int(obs[k]), "observed_per_kbp": "{:.4f}".format(obs[k] / kb),
                     "observed_low": "{:.4f}".format(jl), "observed_high": "{:.4f}".format(jh), "expected_per_kbp": "{:.4f}".format(exp[:, k].mean() / kb),
                     "expected_low": "{:.4f}".format(el), "expected_high": "{:.4f}".format(eh),
                     "share_expected_at_or_below": "{:.2f}".format((exp[:, k] <= obs[k]).mean())})
    pafkit.write_tsv(out / "feature_density.tsv", list(rows[0]), rows)
    pafkit.write_tsv(out / "callable.tsv", ["chrom", "callable_bp"], [{"chrom": c, "callable_bp": sum(b - a for a, b in v)} for c, v in sorted(mask.items())])
    (out / "summary.md").write_text("# Fig. 6A tables\n\n- annotation: {}; protein-coding mRNAs used: {:,}\n- callable bases (>= {} of {} genomes): {:,}\n"
                                    "- SV bubbles at callable positions: {:,} of {:,}; rounds: {} (seed {})\n".format(
                                        annotation, used, args.min_called, len(wide), int(length.sum()), total,
                                        sum(len(v) for v in bubbles.values()), args.rounds, args.seed))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        x = np.arange(len(CLASSES))
        o = np.array([float(r["observed_per_kbp"]) for r in rows]); e = np.array([float(r["expected_per_kbp"]) for r in rows])
        oe = np.array([[o[i] - float(rows[i]["observed_low"]), float(rows[i]["observed_high"]) - o[i]] for i in x]).T
        ee = np.array([[e[i] - float(rows[i]["expected_low"]), float(rows[i]["expected_high"]) - e[i]] for i in x]).T
        fig, ax = plt.subplots(figsize=(8, 4.5))
        ax.bar(x - 0.2, o, 0.4, yerr=np.clip(oe, 0, None), color="#4393c3", capsize=3, label="observed")
        ax.bar(x + 0.2, e, 0.4, yerr=np.clip(ee, 0, None), color="#f4a582", capsize=3, label="expected (random)")
        ax.set_xticks(x, ["coding exon", "5' UTR", "3' UTR", "intron", "upstream", "downstream", "intergenic"], rotation=30)
        ax.set_ylabel("SV bubbles per kbp of callable feature")
        ax.legend(fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        for ext in ("png", "pdf"):
            fig.savefig(out / "fig6a_feature_density.{}".format(ext), dpi=300, bbox_inches="tight")
    except ImportError:
        pass
    print((out / "summary.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
