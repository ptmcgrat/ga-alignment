#!/usr/bin/env python3
"""Figures from summarize_landscape.py's tables (spec section 5, item 7; rewritten in zip 023, revised in zip 024).

Reads graph/<version>/<run>/landscape/<stamp>/ (the newest, or --tables) and writes its figures/ folder, never
overwritten, each figure as PNG (300 dpi) and PDF:
  fig1c_composition  each genome's share of the SV graph's sequence (%), in construction order
  fig3a_heatmap      length differences at the heatmap's SV sites; genomes grouped by species; sites ordered by
                     carrier count, then allele pattern
  fig3b_types        SV alleles by class, inversions in their own panel
  fig3c_lengths      SV allele lengths in groups of carrier counts
  genomes            per genome: SNVs, indels and MNPs per 1,000 called leaves; SV alleles per 1,000 called SV units;
                     inversions as counts (S: Sanger or Cambridge, G: Georgia Tech, U: UMD)
  spectrum           share of each kind's alleles by carrier count
  groups, groups_pairs   alleles specific to a species, ecogroup or subradiation (fixed, private); SV alleles per pair
                     of members of each species (equal-size comparison)
  density_sv, density_snv, density_indel   per 1 Mb window along the linkage groups; inversions boxed, the LG5 W
                     inversion dashed, the LG10 MSY marked
  relationships      allele-mismatch distance between genomes (the reference included) for SV units and SNV leaves,
                     and a PCA of SV alleles; also writes nj_tree_sv.nwk and nj_tree_snv.nwk
  pca_individuals, pca_species   PCA of SV alleles (PC1-2, PC3-4) on one genome per family unit (FAMILIES: the first
                     member kept) and on one genome per species (its RefSeq assembly)
--only draws a subset of these (comma-separated: composition, sv, genomes, spectrum, groups, density, relationships,
pca, units); --out-name names the new figures folder (default: figures).
  relationships_units   the relationships figure on one genome per family unit (relatives left out), with
                     nj_tree_sv_units.nwk and nj_tree_snv_units.nwk, to compare with the all-genome version
Dry run by default; --go draws.
"""
import argparse
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
SV = ("complete_deletion", "partial_deletion", "partial_insertion", "complete_insertion", "inversion")
COLORS = {"complete_deletion": "#A6611A", "partial_deletion": "#DFC27D", "partial_insertion": "#80CDC1",
          "complete_insertion": "#018571", "inversion": "#222222", "snv": "#3182bd", "indel": "#9ecae1", "mnp": "#756bb1",
          "sv": "#e6550d"}
LABEL = {c: c.replace("_", " ") for c in COLORS}
LABEL.update({"snv": "SNVs", "indel": "indels (< 50 bp)", "mnp": "MNPs", "sv": "SVs (>= 50 bp)"})
INSDEL = SV[:4]
SOURCE = {g: "S" for g in ("AC_SAMEA123396440", "AC_SAMEA123396441", "AC_fAstCal68", "AS_SAMEA123396442", "AS_Sanger",
                          "DT_SAMEA123396444", "MZ_SAMEA123396453", "MZ_SAMEA123396454")}
SOURCE["MZ_UMD2025"] = "U"
LG = {"NC_1351{:02d}.1".format(67 + k): "LG{}".format(k + 1) for k in range(20)}
LG.update({"NC_135187.1": "LG22", "NC_135188.1": "LG23"})
INVERSIONS = {"LG2": (19.75, 43.56), "LG9": (14.92, 32.76), "LG10": (11.80, 29.91), "LG11": (8.30, 30.40),
              "LG13": (2.40, 23.12), "LG20": (19.62, 33.25)}
W_LG5, MSY = (19.66, 26.73), ("LG10", 24.78, 24.98)
# each species' RefSeq assembly (spec section 6, 2026-12-03)
REPRESENTATIVES = ("MZ_NMK2024a", "AC_fAstCal68", "AS_Sanger", "CV_CV1m", "DT_005m", "MC_MC1m", "RC_006pf", "YH_YH1m")
# family units, the member kept first (spec section 6): one fish assembled twice; the MC family; the lab's MZ siblings;
# MZ_MZ4f and MZ_UMD2025 (close by distance; the records disagree); the farm-raised DT pair
FAMILIES = (("AS_Sanger", "AS_SAMEA123396442"), ("MC_MC1m", "MC_MC2f", "MC_MC3m"), ("MZ_NMK2024a", "MZ_NMetZ"),
            ("MZ_MZ4f", "MZ_UMD2025"), ("DT_005m", "DT_004f"))
NOT_INDEPENDENT = tuple(g for family in FAMILIES for g in family[1:])


def carrier_groups(n):
    edges = [1, 2, 3, max(4, round(n * 0.25)), max(5, round(n * 0.55)), max(6, n - 3), n]
    groups, lo = [], 1
    for hi in edges:
        if hi >= lo:
            groups.append((lo, min(hi, n)))
            lo = hi + 1
    return [g for g in groups if g[0] <= g[1]]


def neighbor_joining(names, D):
    nodes, D = list(names), [list(r) for r in D]
    while len(nodes) > 2:
        n, r = len(nodes), [sum(row) for row in D]
        _, i, j = min(((n - 2) * D[a][b] - r[a] - r[b], a, b) for a in range(n) for b in range(a + 1, n))
        li = 0.5 * D[i][j] + (r[i] - r[j]) / (2 * (n - 2))
        lj = D[i][j] - li
        new = "({}:{:.5f},{}:{:.5f})".format(nodes[i], max(li, 0), nodes[j], max(lj, 0))
        row = [0.5 * (D[i][k] + D[j][k] - D[i][j]) for k in range(n)]
        keep = [k for k in range(n) if k not in (i, j)]
        D = [[D[a][b] for b in keep] + [row[a]] for a in keep] + [[row[b] for b in keep] + [0.0]]
        nodes = [nodes[k] for k in keep] + [new]
    return "({}:{:.5f},{}:{:.5f});".format(nodes[0], D[0][1] / 2, nodes[1], D[0][1] / 2)


def save(plt, fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(out / "{}.{}".format(name, ext), dpi=300, bbox_inches="tight")
    plt.close(fig)


def tidy(ax):
    ax.spines[["top", "right"]].set_visible(False)


def draw_composition(plt, d, out):
    rows = pafkit.read_table(d / "composition.tsv")
    fig, ax = plt.subplots(figsize=(8, 0.3 * len(rows) + 1.2))
    names = [r["genome"] + (" (LG10 only)" if r["genome"] == "YH_LG10Y" else "") for r in rows][::-1]
    pct = [float(r["percent"]) for r in rows][::-1]
    bars = ax.barh(names, pct, color=["#3182bd" if i == len(rows) - 1 else "#9ecae1" for i in range(len(rows))])
    for b, p in zip(bars, pct):
        ax.text(b.get_width(), b.get_y() + b.get_height() / 2, " {:.2f}%".format(p), va="center", fontsize=7)
    ax.set_xlabel("Share of the SV graph's sequence (%), in construction order")
    ax.tick_params(axis="y", labelsize=8)
    tidy(ax)
    save(plt, fig, out, "fig1c_composition")


def draw_sv(plt, np, d, out):
    rows = pafkit.read_table(d / "sv_heatmap.tsv")
    genomes = sorted([k for k in rows[0] if k not in ("chrom", "pos", "carriers")], key=lambda g: (g.split("_")[0], g)) if rows else []
    if rows:
        raw = np.array([[np.nan if r[g] == "NA" else float(r[g]) for r in rows] for g in genomes])
        val = np.sign(raw) * np.log10(1 + np.abs(raw))
        sign = np.nan_to_num(np.sign(raw)).astype(int) + 1
        order = np.lexsort(tuple(sign[::-1]) + (np.array([int(r["carriers"]) for r in rows]),))
        cmap = plt.get_cmap("BrBG").with_extremes(bad="#d9d9d9")
        fig, ax = plt.subplots(figsize=(12, 0.3 * len(genomes) + 1.5))
        im = ax.imshow(np.ma.masked_invalid(val[:, order]), aspect="auto", cmap=cmap, vmin=-5, vmax=5, interpolation="nearest")
        ax.set_yticks(range(len(genomes)), genomes, fontsize=8)
        ax.set_xticks([])
        ax.set_xlabel("{:,} random SV sites, ordered by number of carriers (left: private), then allele pattern".format(len(rows)))
        bar = fig.colorbar(im, ax=ax, ticks=[-5, -3, -2, -1, 0, 1, 2, 3, 5], fraction=0.03)
        bar.ax.set_yticklabels(["-100k", "-1k", "-100", "-10", "0", "10", "100", "1k", "100k"], fontsize=7)
        bar.set_label("Length difference vs reference (bp)", fontsize=8)
        save(plt, fig, out, "fig3a_heatmap")
    types = {r["class"]: int(r["alleles"]) for r in pafkit.read_table(d / "sv_types.tsv")}
    fig, (ax, axi) = plt.subplots(1, 2, figsize=(7, 4.5), gridspec_kw={"width_ratios": [4, 1], "wspace": 0.5})
    for axis, classes in ((ax, INSDEL), (axi, ("inversion",))):
        bars = axis.bar([LABEL[c] for c in classes], [types.get(c, 0) for c in classes], color=[COLORS[c] for c in classes])
        for b_, c in zip(bars, classes):
            axis.text(b_.get_x() + b_.get_width() / 2, b_.get_height(), "{:,}".format(types.get(c, 0)), ha="center", va="bottom", fontsize=8)
        axis.tick_params(axis="x", rotation=40, labelsize=8)
        tidy(axis)
    ax.set_ylabel("SV alleles")
    axi.set_title("own scale", fontsize=8)
    save(plt, fig, out, "fig3b_types")
    lengths = pafkit.read_table(d / "sv_lengths.tsv")
    n = max([int(r["carriers"]) for r in lengths] + [len(genomes), 1])
    groups = carrier_groups(n)
    fig, axes = plt.subplots(len(groups), 1, figsize=(6, 1.5 * len(groups) + 0.8), sharex=True, squeeze=False)
    for ax, (lo, hi) in zip(axes[:, 0], groups):
        for c in SV:
            hist = {}
            for r in lengths:
                if r["class"] == c and lo <= int(r["carriers"]) <= hi:
                    x = 10 ** (float(r["log10_length_bin"]) + 0.05) if r["log10_length_bin"] != "0" else 1.0
                    hist[x] = hist.get(x, 0) + int(r["alleles"])
            if hist:
                xs = sorted(hist)
                ax.plot(xs, [hist[x] for x in xs], color=COLORS[c], lw=1.5, label=LABEL[c])
        ax.axvline(50, ls="--", color="black", lw=0.8)
        ax.set_xscale("log")
        ax.text(1.01, 0.5, str(lo) if lo == hi else "{}-{}".format(lo, hi), transform=ax.transAxes, va="center", fontsize=9)
        tidy(ax)
    axes[-1, 0].set_xlabel("Length difference of the SV allele (bp)")
    axes[len(groups) // 2, 0].set_ylabel("SV alleles")
    axes[0, 0].legend(fontsize=7, ncol=2, loc="upper right")
    save(plt, fig, out, "fig3c_lengths")


def draw_genomes(plt, d, out):
    rows = pafkit.read_table(d / "genomes.tsv")
    names = ["{} ({})".format(r["genome"], SOURCE.get(r["genome"], "G")) for r in rows][::-1]
    panels = (("SNVs", ("snv",), "called_leaves"), ("Indels (< 50 bp)", ("indel",), "called_leaves"), ("MNPs", ("mnp",), "called_leaves"),
              ("SV insertions and deletions", INSDEL, "called_units"), ("Inversions", ("inversion",), None))
    fig, axes = plt.subplots(1, 5, figsize=(18, 0.28 * len(rows) + 1.5), sharey=True)
    for ax, (title, keys, denom) in zip(axes, panels):
        left = [0.0] * len(rows)
        for k in keys:
            vals = [(1000 * int(r[k]) / max(int(r[denom]), 1)) if denom else int(r[k]) for r in rows][::-1]
            ax.barh(names, vals, left=left, color=COLORS[k], label=LABEL[k] if len(keys) > 1 else None)
            left = [a_ + b_ for a_, b_ in zip(left, vals)]
        if denom is None:
            for y, v in enumerate(left):
                ax.text(v, y, " {:.0f}".format(v), va="center", fontsize=6)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("per 1,000 called {}".format("leaves" if denom == "called_leaves" else "SV units") if denom else "alleles carried")
        tidy(ax)
    axes[3].legend(fontsize=6)
    axes[0].tick_params(axis="y", labelsize=7)
    save(plt, fig, out, "genomes")


def draw_spectrum(plt, d, out):
    rows = pafkit.read_table(d / "spectrum.tsv")
    fig, ax = plt.subplots(figsize=(6, 4))
    for k in ("snv", "indel", "mnp", "sv"):
        pts = sorted((int(r["carriers"]), int(r["alleles"])) for r in rows if r["kind"] == k)
        total = sum(v for _, v in pts) or 1
        ax.plot([c for c, _ in pts], [100 * v / total for _, v in pts], marker="o", ms=3, color=COLORS[k], label=LABEL[k])
    ax.set_yscale("log")
    ax.set_xlabel("Genomes carrying the non-reference allele")
    ax.set_ylabel("% of the kind's alleles")
    ax.legend(fontsize=8)
    tidy(ax)
    save(plt, fig, out, "spectrum")


def draw_groups(plt, d, out):
    rows = pafkit.read_table(d / "groups.tsv")
    levels = ("species", "ecogroup", "subradiation")
    fig, axes = plt.subplots(3, 3, figsize=(14, 9), squeeze=False)
    for i, kind in enumerate(("sv", "indel", "snv")):
        for j, level in enumerate(levels):
            ax = axes[i, j]
            names = sorted({r["group"] for r in rows if r["level"] == level})
            get = lambda g, s: sum(int(r["alleles"]) for r in rows if r["level"] == level and r["group"] == g and r["status"] == s and r["kind"] == kind)
            fixed = [get(g, "fixed") for g in names]
            priv = [get(g, "private") for g in names]
            ax.bar(names, fixed, color="#3182bd", label="fixed")
            ax.bar(names, priv, bottom=fixed, color="#9ecae1", label="private")
            ax.set_title("{}: {}".format(level, LABEL.get(kind, kind)), fontsize=9)
            ax.tick_params(axis="x", rotation=45, labelsize=7)
            tidy(ax)
    axes[0, 0].legend(fontsize=7)
    fig.tight_layout()
    save(plt, fig, out, "groups")
    pairs = pafkit.read_table(d / "groups_pairs.tsv")
    if pairs:
        fig, ax = plt.subplots(figsize=(7, 4))
        names = [r["species"] for r in pairs]
        fixed = [float(r["mean_fixed_per_pair"]) for r in pairs]
        priv = [float(r["mean_private_per_pair"]) for r in pairs]
        ax.bar(names, fixed, color="#3182bd", label="fixed in the pair")
        ax.bar(names, priv, bottom=fixed, color="#9ecae1", label="in one of the pair")
        for i, r in enumerate(pairs):
            ax.text(i, fixed[i] + priv[i], " {} pairs".format(r["pairs"]), ha="center", va="bottom", fontsize=7, rotation=90)
        ax.set_ylabel("SV alleles found in no other species, per pair")
        ax.legend(fontsize=8)
        tidy(ax)
        save(plt, fig, out, "groups_pairs")


def draw_density(plt, np, d, out):
    rows = pafkit.read_table(d / "windows.tsv")
    for kind in ("sv", "snv", "indel"):
        data = {}
        for r in rows:
            if r["kind"] == kind and r["chrom"] in LG:
                data.setdefault(LG[r["chrom"]], {})[int(r["window_mb"])] = int(r["sites"])
        if not data:
            continue
        chroms = sorted(data, key=lambda c: int(c[2:]))
        width = max(max(v) for v in data.values()) + 1
        vmax = np.percentile([x for v in data.values() for x in v.values()], 99)
        fig, ax = plt.subplots(figsize=(12, 0.32 * len(chroms) + 1.2))
        mat = np.full((len(chroms), width), np.nan)
        for i, c in enumerate(chroms):
            for w, v in data[c].items():
                mat[i, w] = v
        cmap = plt.get_cmap("Blues").with_extremes(bad="white")
        im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=vmax, interpolation="nearest")
        for i, c in enumerate(chroms):
            boxes = [(INVERSIONS[c], "-")] if c in INVERSIONS else []
            if c == "LG5":
                boxes.append((W_LG5, "--"))
            for (a, b), ls in boxes:
                ax.add_patch(plt.Rectangle((a - 0.5, i - 0.5), b - a, 1, fill=False, ec="#e6550d", lw=1.2, ls=ls))
            if c == MSY[0]:
                ax.plot([MSY[1] - 0.5, MSY[1] - 0.5], [i - 0.5, i + 0.5], color="#de2d26", lw=2)
        ax.set_yticks(range(len(chroms)), chroms, fontsize=8)
        ax.set_xlabel("Position (Mb)")
        fig.colorbar(im, ax=ax, fraction=0.02).set_label("{} sites per Mb".format(LABEL[kind]), fontsize=8)
        save(plt, fig, out, "density_" + kind)


def read_sites(np, path):
    with gzip.open(path, "rt") as fh:
        names = fh.readline().rstrip("\n").split("\t")[1].split(",")
        fh.readline()
        rows = [[-1 if x == "." else int(x) for x in line.rstrip("\n").split("\t")[2].split(",")] for line in fh]
    return names, np.array(rows, dtype=np.int16).reshape(-1, len(names))


def mismatch(np, G):
    n = G.shape[1]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            both = (G[:, i] >= 0) & (G[:, j] >= 0)
            D[i, j] = D[j, i] = float((G[both, i] != G[both, j]).mean()) if both.any() else 1.0
    return D


def pca_scores(np, G, n):
    """PCA of one-hot alleles (missing set to the allele's mean); returns scores for 4 PCs and each PC's share."""
    cols = []
    for k in range(G.shape[0]):
        alleles = set(G[k][G[k] >= 0].tolist())
        if len(alleles) < 2:
            continue
        for a in alleles:
            col = np.where(G[k] < 0, np.nan, (G[k] == a).astype(float))
            cols.append(np.where(np.isnan(col), np.nanmean(col), col))
    X = np.array(cols).T if cols else np.zeros((n, 4))
    X = X - X.mean(axis=0)
    u, sv, _ = np.linalg.svd(X, full_matrices=False)
    k = min(4, len(sv))
    pcs = np.zeros((n, 4))
    pcs[:, :k] = u[:, :k] * sv[:k]
    share = np.zeros(4)
    share[:k] = (sv ** 2 / max((sv ** 2).sum(), 1e-12))[:k]
    return pcs, share


def draw_pca(plt, np, d, out):
    names, G = read_sites(np, d / "sv_sites.tsv.gz")
    species = lambda n: n.split("_")[0]
    reps = []
    for sp in sorted({species(n) for n in names}):
        members = [n for n in names if species(n) == sp]
        reps.append(next((n for n in REPRESENTATIVES if n in members), members[0]))
    sets = (("pca_individuals", [n for n in names if n not in NOT_INDEPENDENT], "one genome per independent individual"),
            ("pca_species", reps, "one genome per species (its RefSeq assembly)"))
    for fname, chosen, title in sets:
        idx = [names.index(n) for n in chosen]
        pcs, share = pca_scores(np, G[:, idx], len(idx))
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), gridspec_kw={"wspace": 0.3})
        sps = sorted({species(n) for n in chosen})
        for ax, (a, b) in zip(axes, ((0, 1), (2, 3))):
            for k, sp in enumerate(sps):
                j = [i for i, n in enumerate(chosen) if species(n) == sp]
                ax.scatter(pcs[j, a], pcs[j, b], color=plt.get_cmap("tab10")(k), label=sp, s=45)
            if names[0] in chosen:
                r = chosen.index(names[0])
                ax.scatter(pcs[r, a], pcs[r, b], marker="*", s=220, facecolor="none", edgecolor="black", label="reference")
            ax.set_xlabel("PC{} ({:.1f}%)".format(a + 1, 100 * share[a]))
            ax.set_ylabel("PC{} ({:.1f}%)".format(b + 1, 100 * share[b]))
            tidy(ax)
        axes[0].legend(fontsize=7)
        fig.suptitle("PCA of SV alleles: {} ({} genomes)".format(title, len(chosen)), fontsize=10)
        save(plt, fig, out, fname)


def draw_relationships(plt, np, d, out, drop=(), suffix="", note=""):
    names, Gsv = read_sites(np, d / "sv_sites.tsv.gz")
    _, Gsnv = read_sites(np, d / "snv_sites.tsv.gz")
    reference = names[0]
    cols = [j for j, n in enumerate(names) if n not in drop]
    names, Gsv, Gsnv = [names[j] for j in cols], Gsv[:, cols], Gsnv[:, cols]
    order = sorted(range(len(names)), key=lambda j: (names[j].split("_")[0], j != 0, names[j]))
    labels = [names[j] for j in order]
    fig, axes = plt.subplots(1, 3, figsize=(21, 6.5), gridspec_kw={"wspace": 0.45})
    for ax, (tag, G) in zip(axes[:2], (("SV units", Gsv), ("SNV leaves", Gsnv))):
        D = mismatch(np, G) if len(G) else np.zeros((len(names), len(names)))
        (out / "nj_tree_{}{}.nwk".format("sv" if tag.startswith("SV") else "snv", suffix)).write_text(
            neighbor_joining(labels, [[D[a, b] for b in order] for a in order]) + "\n")
        im = ax.imshow(D[np.ix_(order, order)], cmap="Blues_r", interpolation="nearest")
        ax.set_xticks(range(len(labels)), labels, rotation=90, fontsize=6)
        ax.set_yticks(range(len(labels)), labels, fontsize=6)
        ax.set_title("{}: share of co-called sites with different alleles".format(tag), fontsize=9)
        fig.colorbar(im, ax=ax, fraction=0.04)
    pcs, share = pca_scores(np, Gsv, len(names))
    species = sorted({nm.split("_")[0] for nm in names})
    for k, sp in enumerate(species):
        idx = [j for j in range(len(names)) if names[j].startswith(sp + "_")]
        axes[2].scatter(pcs[idx, 0], pcs[idx, 1], color=plt.get_cmap("tab10")(k), label=sp, s=40)
    if reference in names:
        r = names.index(reference)
        axes[2].scatter(pcs[r, 0], pcs[r, 1], marker="*", s=200, facecolor="none", edgecolor="black", label="reference")
    axes[2].set_xlabel("PC1 ({:.1f}%)".format(100 * share[0]))
    axes[2].set_ylabel("PC2 ({:.1f}%)".format(100 * share[1]) if len(share) > 1 else "PC2")
    axes[2].set_title("PCA of SV alleles{}".format(note), fontsize=9)
    axes[2].legend(fontsize=7)
    tidy(axes[2])
    save(plt, fig, out, "relationships" + suffix)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--tables", type=Path, help="a landscape tables folder (default: the newest)")
    p.add_argument("--only", help="comma-separated figure groups to draw (default: all)")
    p.add_argument("--out-name", default="figures", help="the new figures folder (default: %(default)s)")
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    base = Path(args.scratch).expanduser() / "graph" / args.version / args.run / "landscape"
    found = sorted(x for x in base.iterdir() if x.is_dir() and (x / "genomes.tsv").exists()) if base.exists() else []
    tables = args.tables or (found[-1] if found else None)
    if tables is None or not (Path(tables) / "genomes.tsv").exists():
        raise SystemExit("no finished landscape tables under {} (run summarize_landscape.py --go first)".format(base))
    out = Path(tables) / args.out_name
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
    d = Path(tables)
    steps = {"composition": lambda: draw_composition(plt, d, out), "sv": lambda: draw_sv(plt, np, d, out),
             "genomes": lambda: draw_genomes(plt, d, out), "spectrum": lambda: draw_spectrum(plt, d, out),
             "groups": lambda: draw_groups(plt, d, out), "density": lambda: draw_density(plt, np, d, out),
             "relationships": lambda: draw_relationships(plt, np, d, out), "pca": lambda: draw_pca(plt, np, d, out),
             "units": lambda: draw_relationships(plt, np, d, out, NOT_INDEPENDENT, "_units", " (one genome per family unit)")}
    wanted = args.only.split(",") if args.only else list(steps)
    unknown = [w for w in wanted if w not in steps]
    if unknown:
        raise SystemExit("unknown figure groups: {} (choose from {})".format(", ".join(unknown), ", ".join(steps)))
    for w in wanted:
        steps[w]()
    print("figures: " + ", ".join(sorted(x.name for x in out.iterdir() if x.suffix == ".png")))
    return 0


if __name__ == "__main__":
    sys.exit(main())
