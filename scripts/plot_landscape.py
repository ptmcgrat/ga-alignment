#!/usr/bin/env python3
"""Figures from summarize_landscape.py's tables (spec section 5, item 7): graph composition (after Quah et al. 2025,
Fig. 1C) and the SV landscape (their Fig. 3A-C).

Reads graph/<version>/<run>/landscape/<stamp>/ (the newest, or --tables) and writes its figures/ folder, never
overwritten: fig1c_composition, fig3a_heatmap, fig3b_types, fig3c_lengths, each as PNG (300 dpi) and PDF.
Fig. 1C: new sequence per genome in construction order, the private part darker (the reference's total is given in the
title, not drawn); graph sequence by the number of genome-wide genomes crossing it; expected graph size for k genomes.
Fig. 3A: each genome's length difference at the heatmap bubbles, signed log scale (teal insertion, brown deletion, gray
missing); genomes grouped by species, bubbles ordered by allele pattern (not clustered). Fig. 3B: non-reference alleles
by type. Fig. 3C: alleles by length difference in groups of carrier counts, one line per type; dashed line at 50 bp.
Dry run by default; --go draws.
"""
import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
TYPES = ("complete_deletion", "partial_deletion", "partial_insertion", "complete_insertion", "substitution_inversion")
COLORS = {"complete_deletion": "#A6611A", "partial_deletion": "#DFC27D", "partial_insertion": "#80CDC1",
          "complete_insertion": "#018571", "substitution_inversion": "#222222"}
LABELS = {t: t.replace("_", " ").replace("substitution inversion", "substitution/inversion") for t in TYPES}


def carrier_groups(n):
    """Seven groups of carrier counts for n genome-wide non-reference genomes (1, 2, ..., n), like Quah's 7 panels."""
    edges = [1, 2, 3, max(4, round(n * 0.25)), max(5, round(n * 0.55)), max(6, n - 3), n]
    groups, lo = [], 1
    for hi in edges:
        if hi >= lo:
            groups.append((lo, min(hi, n)))
            lo = hi + 1
    return [g for g in groups if g[0] <= g[1]]


def save(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out / "{}.{}".format(name, ext), dpi=300, bbox_inches="tight")


def fig1c(plt, d, out):
    comp = pafkit.read_table(d / "composition.tsv")
    freq = pafkit.read_table(d / "frequency.tsv")
    growth = pafkit.read_table(d / "growth.tsv")
    ref, rest = comp[0], comp[1:]
    fig, axes = plt.subplots(1, 3, figsize=(15, max(4, 0.28 * len(rest) + 1.5)), gridspec_kw={"width_ratios": [1.3, 1, 1]})
    names = [r["genome"] for r in rest][::-1]
    new = [float(r["new_bp"]) / 1e6 for r in rest][::-1]
    priv = [float(r["private_bp"]) / 1e6 for r in rest][::-1]
    axes[0].barh(names, new, color="#9ecae1", label="new, shared with later genomes")
    axes[0].barh(names, priv, color="#3182bd", label="private")
    axes[0].set_xlabel("Mb added, in construction order")
    axes[0].set_title("Reference {}: {:.1f} Mb".format(ref["genome"], float(ref["new_bp"]) / 1e6), fontsize=10)
    axes[0].legend(fontsize=8, loc="lower right")
    fx = [int(r["genomes"]) for r in freq if int(r["genomes"]) > 0]
    fy = [float(r["bp"]) / 1e6 for r in freq if int(r["genomes"]) > 0]
    axes[1].bar(fx, fy, color="#6baed6")
    axes[1].set_xlabel("Genome-wide genomes crossing the sequence")
    axes[1].set_ylabel("Mb")
    gx = [int(r["genomes"]) for r in growth]
    gy = [float(r["expected_bp"]) / 1e6 for r in growth]
    axes[2].plot(gx, gy, marker="o", color="#3182bd", lw=2, ms=4)
    axes[2].set_xlabel("Genomes (random choice, expected)")
    axes[2].set_ylabel("Graph size, Mb")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    save(fig, out, "fig1c_composition")
    plt.close(fig)


def fig3a(plt, np, d, out):
    rows = pafkit.read_table(d / "sv_heatmap.tsv")
    if not rows:
        return
    genomes = sorted([k for k in rows[0] if k not in ("chrom", "pos")], key=lambda g: (g.split("_")[0], g))
    raw = np.array([[np.nan if r[g] == "NA" else float(r[g]) for r in rows] for g in genomes])
    val = np.sign(raw) * np.log10(1 + np.abs(raw))
    sign = np.nan_to_num(np.sign(raw)).astype(int) + 1
    order = np.lexsort(sign[::-1])
    cmap = plt.get_cmap("BrBG").copy()
    cmap.set_bad("#d9d9d9")
    fig, ax = plt.subplots(figsize=(12, 0.3 * len(genomes) + 1.5))
    im = ax.imshow(np.ma.masked_invalid(val[:, order]), aspect="auto", cmap=cmap, vmin=-5, vmax=5, interpolation="nearest")
    ax.set_yticks(range(len(genomes)), genomes, fontsize=8)
    ax.set_xticks([])
    ax.set_xlabel("{:,} random SV bubbles, ordered by allele pattern".format(len(rows)))
    bar = fig.colorbar(im, ax=ax, ticks=[-5, -3, -2, -1, 0, 1, 2, 3, 5], fraction=0.03)
    bar.ax.set_yticklabels(["-100k", "-1k", "-100", "-10", "0", "10", "100", "1k", "100k"], fontsize=7)
    bar.set_label("Length difference vs reference (bp)", fontsize=8)
    save(fig, out, "fig3a_heatmap")
    plt.close(fig)


def fig3b(plt, d, out):
    counts = {r["type"]: int(r["alleles"]) for r in pafkit.read_table(d / "sv_types.tsv")}
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    bars = ax.bar([LABELS[t] for t in TYPES], [counts.get(t, 0) for t in TYPES], color=[COLORS[t] for t in TYPES])
    for b, t in zip(bars, TYPES):
        ax.text(b.get_x() + b.get_width() / 2, b.get_height(), "{:,}".format(counts.get(t, 0)), ha="center", va="bottom", fontsize=8)
    ax.set_ylabel("Non-reference alleles")
    ax.tick_params(axis="x", rotation=40, labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, out, "fig3b_types")
    plt.close(fig)


def fig3c(plt, d, out):
    rows = pafkit.read_table(d / "sv_lengths.tsv")
    n = max([int(r["carriers"]) for r in rows] + [1])
    n = max(n, len([k for k in (pafkit.read_table(d / "sv_heatmap.tsv") or [{}])[0] if k not in ("chrom", "pos")]))
    groups = carrier_groups(n)
    fig, axes = plt.subplots(len(groups), 1, figsize=(6, 1.5 * len(groups) + 0.8), sharex=True)
    axes = axes if len(groups) > 1 else [axes]
    for ax, (lo, hi) in zip(axes, groups):
        for t in TYPES:
            hist = {}
            for r in rows:
                if r["type"] == t and lo <= int(r["carriers"]) <= hi:
                    x = float(r["log10_length_bin"]) + 0.05 if r["log10_length_bin"] != "0" else 0.0
                    hist[x] = hist.get(x, 0) + int(r["alleles"])
            if hist:
                xs = sorted(hist)
                ax.plot([10 ** x for x in xs], [hist[x] for x in xs], color=COLORS[t], lw=1.5, label=LABELS[t])
        ax.axvline(50, ls="--", color="black", lw=0.8)
        ax.set_xscale("log")
        ax.text(1.01, 0.5, str(lo) if lo == hi else "{}-{}".format(lo, hi), transform=ax.transAxes, va="center", fontsize=9)
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].set_xlabel("Length difference of the non-reference allele (bp)")
    axes[len(axes) // 2].set_ylabel("Alleles")
    axes[0].legend(fontsize=7, ncol=2, loc="upper right")
    save(fig, out, "fig3c_lengths")
    plt.close(fig)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--tables", type=Path, help="a landscape tables folder (default: the newest)")
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    base = Path(args.scratch).expanduser() / "graph" / args.version / args.run / "landscape"
    tables = args.tables or (sorted(x for x in base.iterdir() if x.is_dir())[-1] if base.exists() and any(base.iterdir()) else None)
    if tables is None or not (Path(tables) / "summary.md").exists():
        raise SystemExit("no finished landscape tables under {} (run summarize_landscape.py --go first)".format(base))
    out = Path(tables) / "figures"
    print("plot_landscape.py: {} -> {}".format(tables, out))
    if not args.go:
        print("Dry run: nothing has been drawn. Add --go to draw.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    out.mkdir()
    fig1c(plt, Path(tables), out)
    fig3a(plt, np, Path(tables), out)
    fig3b(plt, Path(tables), out)
    fig3c(plt, Path(tables), out)
    print("figures: " + ", ".join(sorted(x.name for x in out.iterdir())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
