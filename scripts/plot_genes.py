#!/usr/bin/env python3
"""Paper figures 6A-C from the tables of feature_density.py and gene_conservation.py (zip 027).

Reads the newest graph/<version>/<run>/genes/<stamp>/feature_density.tsv and conservation/<stamp>/ (per_genome.tsv,
gene_conservation.tsv.gz); writes graph/<version>/<run>/paper_figures/<stamp>/:
  fig6a_ratio   observed / expected sites per gene feature for SVs, minigraph bubbles (the calibration), indels, MNPs
                and SNVs, with Poisson 95% intervals
  fig6a_bars    sites per kbp of callable feature, observed (Poisson 95%) and expected, one panel per kind
  fig6b         genes covered above 95% per genome, gene body and exons, grouped by species, Quah et al.'s ranges shaded
  fig6c_50, fig6c_95   genes by the number of genomes covering them above 50% (Quah et al.'s presence threshold) and
                95%, the reference counted (1 = the reference only), counts on the bars; spectrum_50.tsv, spectrum_95.tsv
Genome-wide genomes exclude --exclude (default YH_LG10Y). Dry run by default; --go draws.
"""
import argparse
import datetime
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
CL = ("exon", "5UTR", "3UTR", "intron", "upstream", "downstream", "intergenic")
LB = ("coding exon", "5\u2032 UTR", "3\u2032 UTR", "intron", "upstream 2 kb", "downstream 2 kb", "intergenic")
KIND = (("sv", "SVs (Cactus SV units)", "#2166ac", "o", "-"), ("minigraph", "minigraph bubbles (calibration)", "#67a9cf", "o", "--"),
        ("indel", "indels (< 50 bp)", "#b2182b", "s", "-"), ("mnp", "MNPs", "#762a83", "D", "-"), ("snv", "SNVs", "#1b7837", "^", "-"))
SPECIES_ORDER = ("MZ", "AC", "MC", "AS", "YH", "CV", "DT", "RC")
QUAH = {"body": (83.2, 85.6), "exon": (93.5, 94.7)}


def spectrum(path, reference, wide, threshold):
    """{part: {k: genes}}: genes covered above threshold in k genomes, the reference counted."""
    out = {"body": {}, "exon": {}}
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = [header.index(s) for s in [reference] + wide if s in header]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            k = sum(float(f[i]) > threshold for i in idx)
            out[f[5]][k] = out[f[5]].get(k, 0) + 1
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--exclude", action="append", default=None)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    samples = [line.split("\t")[0] for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    reference, wide = samples[0], [s for s in samples[1:] if s not in exclude]
    fd = sorted((folder / "genes").glob("*/feature_density.tsv"))
    cons = sorted(d for d in (folder / "conservation").glob("*") if (d / "gene_conservation.tsv.gz").exists())
    if not fd or not cons:
        raise SystemExit("missing input: feature_density.tsv ({}) and conservation tables ({}): run zip 026's scripts first".format(len(fd), len(cons)))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "paper_figures" / stamp
    print("plot_genes.py: {} and {} -> {}".format(fd[-1], cons[-1], out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to draw.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    out.mkdir(parents=True)
    save = lambda fig, name: [fig.savefig(out / "{}.{}".format(name, ext), dpi=300, bbox_inches="tight") for ext in ("png", "pdf")]
    rows = {(r["kind"], r["feature"]): r for r in pafkit.read_table(fd[-1])}
    kinds = [k for k in KIND if all((k[0], c) in rows for c in CL)]
    x = np.arange(len(CL))
    get = lambda k, col: np.array([float(rows[(k, c)][col]) for c in CL])
    fig, ax = plt.subplots(figsize=(8.6, 4.9))
    for i, (k, lab, col, mk, ls) in enumerate(kinds):
        c, e = get(k, "sites"), get(k, "expected_per_kbp") * get(k, "callable_bp") / 1000
        r = c / e
        xs = x + (i - (len(kinds) - 1) / 2) * 0.1
        ax.plot(xs, r, ls=ls, color=col, lw=1.4, zorder=2)
        ax.errorbar(xs, r, yerr=[1.96 * np.sqrt(c) / e, 1.96 * np.sqrt(c) / e], fmt=mk, color=col, ms=6, capsize=2,
                    mfc="white" if k == "minigraph" else col, mew=1.4, ls="none", zorder=3, label=lab)
    ax.axhline(1, color="#888888", lw=0.8, zorder=1)
    ax.set_yscale("log", base=2)
    ax.set_yticks([0.0625, 0.125, 0.25, 0.5, 1, 2], ["1/16", "1/8", "1/4", "1/2", "1", "2"])
    ax.set_xticks(x, LB, rotation=25, ha="right")
    ax.set_ylabel("observed \u00f7 expected sites")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "fig6a_ratio")
    fig, axes = plt.subplots(1, len(kinds), figsize=(3.8 * len(kinds), 4.2), gridspec_kw={"wspace": 0.32}, squeeze=False)
    for ax, (k, lab, col, mk, ls) in zip(axes[0], kinds):
        c, L = get(k, "sites"), get(k, "callable_bp") / 1000
        ax.bar(x - 0.2, c / L, 0.4, yerr=1.96 * np.sqrt(c) / L, color=col, capsize=2, label="observed")
        ax.bar(x + 0.2, get(k, "expected_per_kbp"), 0.4, color="#d9d9d9", edgecolor="#7f7f7f", lw=0.6, label="expected (random)")
        ax.set_xticks(x, LB, rotation=40, ha="right", fontsize=8)
        ax.set_title(lab, fontsize=10)
        ax.set_ylabel("sites per kbp of callable feature", fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0][0].legend(fontsize=8, frameon=False)
    save(fig, "fig6a_bars")
    per = [r for r in pafkit.read_table(cons[-1] / "per_genome.tsv") if r["genome"] in wide]
    order = list(SPECIES_ORDER) + sorted({r["genome"].split("_")[0] for r in per} - set(SPECIES_ORDER))
    cmap = {s: plt.get_cmap("tab10")(i % 10) for i, s in enumerate(sorted(order))}
    per.sort(key=lambda r: (order.index(r["genome"].split("_")[0]), -float(r["exon_percent"])))
    fig, ax = plt.subplots(figsize=(8.6, 0.3 * len(per) + 1.0))
    ax.axvspan(*QUAH["body"], color="#4393c3", alpha=0.13, lw=0)
    ax.axvspan(*QUAH["exon"], color="#1b7837", alpha=0.13, lw=0)
    for i, r in enumerate(per):
        col = cmap[r["genome"].split("_")[0]]
        ex, bo = float(r["exon_percent"]), float(r["body_percent"])
        ax.barh(i - 0.19, ex, 0.38, color=col)
        ax.barh(i + 0.19, bo, 0.38, color=col, alpha=0.42)
        ax.text(ex + 0.3, i - 0.19, "{:.1f}".format(ex), va="center", fontsize=7)
        ax.text(bo + 0.3, i + 0.19, "{:.1f}".format(bo), va="center", fontsize=7, color="#555555")
    ax.set_yticks(range(len(per)), [r["genome"] for r in per], fontsize=8)
    for t, r in zip(ax.get_yticklabels(), per):
        t.set_color(cmap[r["genome"].split("_")[0]])
    lo = min(float(r["body_percent"]) for r in per) if per else 60
    ax.set_xlim(max(0, min(lo, QUAH["body"][0]) - 5), 100)
    ax.set_ylim(len(per) - 0.5, -1.7)
    ax.text(sum(QUAH["body"]) / 2, -1.05, "Quah et al.\ngene body", ha="center", va="center", fontsize=7, color="#2166ac")
    ax.text(sum(QUAH["exon"]) / 2, -1.05, "Quah et al.\nexons", ha="center", va="center", fontsize=7, color="#1b7837")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#777777"), plt.Rectangle((0, 0), 1, 1, color="#777777", alpha=0.42)],
              labels=["exons", "gene body"], fontsize=8, frameon=False, loc="lower right")
    ax.set_xlabel("genes covered above 95% by the genome's path (%)")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "fig6b")
    n = len(wide) + 1
    for pct in (50, 95):
        spec = spectrum(cons[-1] / "gene_conservation.tsv.gz", reference, wide, pct / 100)
        pafkit.write_tsv(out / "spectrum_{}.tsv".format(pct), ["genomes", "genes_body", "genes_exon"],
                         [{"genomes": k, "genes_body": spec["body"].get(k, 0), "genes_exon": spec["exon"].get(k, 0)} for k in range(n + 1)])
        ks = np.arange(1, n + 1)
        b = np.array([spec["body"].get(k, 0) for k in ks])
        e = np.array([spec["exon"].get(k, 0) for k in ks])
        fig, ax = plt.subplots(figsize=(11, 4.6))
        ax.bar(ks - 0.2, b, 0.4, color="#4393c3", label="gene body")
        ax.bar(ks + 0.2, e, 0.4, color="#1b7837", label="exons")
        for kk, bb, ee in zip(ks, b, e):
            for xx, vv, cc in ((kk - 0.2, bb, "#2166ac"), (kk + 0.2, ee, "#1b7837")):
                if vv:
                    ax.text(xx, vv * 1.08, "{:,}".format(vv), ha="center", va="bottom", fontsize=6, rotation=90, color=cc)
        ax.set_yscale("log")
        ax.set_ylim(0.8 if (b.min() if len(b) else 1) < 10 else 50, max(b.max(), e.max(), 1) * 6)
        ax.set_xticks(ks)
        ax.set_xlabel("genomes in which the gene is covered above {}% (the reference counted: 1 = the reference only)".format(pct))
        ax.set_ylabel("genes")
        ax.legend(fontsize=8, frameon=False, loc="upper center")
        ax.spines[["top", "right"]].set_visible(False)
        save(fig, "fig6c_{}".format(pct))
    (out / "summary.md").write_text("# Paper figures 6A-C\n\n- from {} and {}\n- genome-wide genomes: {}; the reference counted in Fig. 6C\n".format(fd[-1], cons[-1], len(wide)))
    print("drawn into {}".format(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
