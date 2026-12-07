#!/usr/bin/env python3
"""Species-specific variant density along the genome (proposal A; spec section 5, item 10; zip 027).

Sites are the landscape's counted sites (summarize_landscape.py): SV units holding an SV allele, and leaves holding
SNV, indel or MNP alleles, with at least --min-called genome-wide genomes called. Groups are the species and the groups
spanning several species (deep benthic YH+AS; benthic CV+MC+YH+AS; pelagic DT+RC). A site is specific to a group when
some allele state is carried by the group and by no genome outside it; the reference genome carries REF and counts as
MZ; for a multi-species group the state must be carried by at least two of its species. SV units compare states by
length (--sv-match length: the same kind of change, inversion or not, with lengths within 5% or 10 bp), so that an SNV
inside an insertion makes no new state; small variants compare alleles exactly. A small-variant state is credited to
its own kind (the reference state to every small kind at the leaf).

Windows of --sv-window bp for SVs and --small-window bp for SNVs, indels and MNPs, on the reference. Each window with at
least the minimum number of sites is tested against the group's genome-wide share of specific sites: quasi-binomial
(the binomial variance times the dispersion across windows, at least 1), two-sided normal p-value, Benjamini-Hochberg
q within each group and kind; hotspots and coldspots at q < --fdr. Their overlap with the published inversions, the
LG5 W region and the LG10 MSY is set against expectation.

Writes graph/<version>/<run>/species_windows/<stamp>/: windows.tsv.gz, hotspots.tsv, summary.tsv, regions.tsv,
summary.md and one figure per group. Dry run by default; --go runs it.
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
import summarize_landscape as sl  # noqa: E402
import plot_landscape as pl  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
KINDS = ("sv", "indel", "snv", "mnp")
MULTI = {"deep_benthic": ("YH", "AS"), "benthic": ("CV", "MC", "YH", "AS"), "pelagic": ("DT", "RC")}


def same_state(a, b):
    return a[0] == b[0] and abs(a[1] - b[1]) <= max(10, 0.05 * max(a[1], b[1]))


def specific_groups(species):
    """Groups an allele state is specific to, given the set of species carrying it."""
    if len(species) == 1:
        return list(species)
    return [g for g, members in MULTI.items() if species <= set(members)]


def scan(vcf, reference, wide, min_called, parents, large, sv_match, sv_win, small_win):
    sites, specific = collections.Counter(), collections.Counter()
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                cols = [i for i, s in enumerate(f) if i >= 9 and s in wide]
                spp = [reference.split("_")[0]] + [f[i].split("_")[0] for i in cols]
                continue
            ref = f[3]
            if len(ref) >= 1_000_000:
                continue
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            unit = info.get("LV", "0") == "0" or info.get("PS") in large
            leaf = f[2] not in parents
            if not (unit or leaf):
                continue
            gts = []
            for i in cols:
                g = f[i].split(":", 1)[0].replace("|", "/").split("/")[0]
                gts.append(None if g == "." else int(g))
            if sum(g is not None for g in gts) < min_called:
                continue
            alts = f[4].split(",")
            classes = [None] + [sl.allele_class(ref, a) for a in alts]
            has_sv = unit and any(c in sl.SV for c in classes[1:])
            small = [k for k in ("snv", "indel", "mnp") if leaf and k in classes[1:]]
            if not (has_sv or small):
                continue
            allg = [0] + gts
            carriers = collections.defaultdict(set)
            for s, g in zip(spp, allg):
                if g is not None:
                    carriers[g].add(s)
            pos0 = int(f[1]) - 1
            if has_sv:
                w = (f[0], pos0 // sv_win)
                sites[("sv",) + w] += 1
                if sv_match == "length":
                    seqs = [ref] + alts
                    state = {a: ("inv" if classes[a] == "inversion" else "len", len(seqs[a])) for a in carriers}
                    merged = {a: set().union(*(carriers[b] for b in carriers if same_state(state[a], state[b]))) for a in carriers}
                else:
                    merged = carriers
                for grp in {grp for a in merged for grp in specific_groups(merged[a])}:
                    specific[(grp, "sv") + w] += 1
            if small:
                w = (f[0], pos0 // small_win)
                for k in small:
                    sites[(k,) + w] += 1
                hits = collections.defaultdict(set)
                for a, species in carriers.items():
                    kinds = set(small) if a == 0 else {classes[a]} & set(small)
                    for grp in specific_groups(species):
                        hits[grp] |= kinds
                for grp, kinds in hits.items():
                    for k in kinds:
                        specific[(grp, k) + w] += 1
    return sites, specific


def bh(pvalues):
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    q, running = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        q[i] = running
    return q


def test_windows(rows, fdr):
    """rows: [(window, n, x)]; returns (share, dispersion, [(window, n, x, ratio, z, p, q, call)])."""
    N, X = sum(r[1] for r in rows), sum(r[2] for r in rows)
    if not rows or N == 0 or X in (0, N):
        return (X / N if N else 0.0), None, []
    p = X / N
    pearson = sum((x - n * p) ** 2 / (n * p * (1 - p)) for _, n, x in rows)
    phi = max(1.0, pearson / max(len(rows) - 1, 1))
    out = []
    for w, n, x in rows:
        z = (x - n * p) / math.sqrt(phi * n * p * (1 - p))
        out.append([w, n, x, (x / n) / p, z, math.erfc(abs(z) / math.sqrt(2))])
    for r, q in zip(out, bh([r[5] for r in out])):
        r += [q, ("hot" if r[3] > 1 else "cold") if q < fdr else ""]
    return p, phi, out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--exclude", action="append", default=None, help="left out (default: YH_LG10Y)")
    p.add_argument("--min-called", type=int, default=20)
    p.add_argument("--sv-match", choices=("length", "exact"), default="length")
    p.add_argument("--sv-window", type=int, default=1_000_000)
    p.add_argument("--small-window", type=int, default=100_000)
    p.add_argument("--min-sv-sites", type=int, default=20)
    p.add_argument("--min-small-sites", type=int, default=50)
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    samples = [line.split("\t")[0] for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    vcf = folder / "variants" / "{}.full.vcf.gz".format(args.run)
    if not vcf.exists():
        raise SystemExit("{} is missing".format(vcf))
    wide = [s for s in samples[1:] if s not in exclude]
    species = sorted({s.split("_")[0] for s in [samples[0]] + wide})
    groups = species + [g for g, m in MULTI.items() if sum(s in species for s in m) >= 2]
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "species_windows" / stamp
    print("species_windows.py: {}; {} genome-wide genomes; groups {}; SV states matched by {}; windows {:,} bp (SVs) and {:,} bp "
          "(SNVs, indels, MNPs) -> {}".format(vcf.name, len(wide), ", ".join(groups), args.sv_match, args.sv_window, args.small_window, out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    parents, large = sl.scan_structure(vcf)
    sites, specific = scan(vcf, samples[0], set(wide), args.min_called, parents, large, args.sv_match, args.sv_window, args.small_window)
    out.mkdir(parents=True)
    size = {"sv": args.sv_window}
    minimum = {"sv": args.min_sv_sites}
    rows_all, hot_rows, summary, results = [], [], [], {}
    for grp in groups:
        for k in KINDS:
            win = size.get(k, args.small_window)
            rows = [((c, w), n, specific.get((grp, k, c, w), 0)) for (kk, c, w), n in sorted(sites.items())
                    if kk == k and n >= minimum.get(k, args.min_small_sites)]
            share, phi, tested = test_windows(rows, args.fdr)
            results[(grp, k)] = tested
            for (c, w), n, x, ratio, z, pv, q, call in tested:
                r = {"group": grp, "kind": k, "chrom": c, "start": w * win, "end": (w + 1) * win, "sites": n, "specific": x,
                     "share": "{:.5f}".format(x / n), "ratio": "{:.4f}".format(ratio), "z": "{:.3f}".format(z), "p": "{:.3g}".format(pv),
                     "q": "{:.3g}".format(q), "call": call}
                rows_all.append(r)
                if call:
                    hot_rows.append(r)
            summary.append({"group": grp, "kind": k, "windows_tested": len(tested), "sites": sum(r[1] for r in rows),
                            "specific": sum(r[2] for r in rows), "genome_share": "{:.5f}".format(share),
                            "dispersion": "{:.2f}".format(phi) if phi else "NA",
                            "hot": sum(1 for r in tested if r[7] == "hot"), "cold": sum(1 for r in tested if r[7] == "cold")})
    with gzip.open(out / "windows.tsv.gz", "wt") as fh:
        cols = ["group", "kind", "chrom", "start", "end", "sites", "specific", "share", "ratio", "z", "p", "q", "call"]
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in rows_all))
    pafkit.write_tsv(out / "hotspots.tsv", ["group", "kind", "chrom", "start", "end", "sites", "specific", "share", "ratio", "z", "p", "q", "call"],
                     hot_rows or [])
    pafkit.write_tsv(out / "summary.tsv", list(summary[0]), summary)
    chrom_of = {lg: c for c, lg in pl.LG.items()}
    regions = [("inversion " + lg, chrom_of.get(lg), int(a * 1e6), int(b * 1e6)) for lg, (a, b) in pl.INVERSIONS.items()]
    regions += [("LG5 W region", chrom_of.get("LG5"), int(pl.W_LG5[0] * 1e6), int(pl.W_LG5[1] * 1e6)),
                ("LG10 MSY", chrom_of.get(pl.MSY[0]), int(pl.MSY[1] * 1e6), int(pl.MSY[2] * 1e6))]
    reg_rows = []
    for (grp, k), tested in results.items():
        win = size.get(k, args.small_window)
        if not tested:
            continue
        n_hot, n_cold = sum(1 for r in tested if r[7] == "hot"), sum(1 for r in tested if r[7] == "cold")
        for name, c, a, b in regions:
            inside = [r for r in tested if r[0][0] == c and r[0][1] * win < b and (r[0][1] + 1) * win > a]
            frac = len(inside) / len(tested)
            reg_rows.append({"group": grp, "kind": k, "region": name, "windows_in": len(inside),
                             "hot_in": sum(1 for r in inside if r[7] == "hot"), "hot_expected": "{:.2f}".format(n_hot * frac),
                             "cold_in": sum(1 for r in inside if r[7] == "cold"), "cold_expected": "{:.2f}".format(n_cold * frac)})
    if reg_rows:
        pafkit.write_tsv(out / "regions.tsv", list(reg_rows[0]), reg_rows)
    lines = ["# Species-specific variant density", "", "- {}; {} genome-wide genomes; SV states matched by {}; windows {:,} bp (SVs), "
             "{:,} bp (SNVs, indels, MNPs); minimum sites {} and {}; q < {}".format(vcf.name, len(wide), args.sv_match, args.sv_window,
                                                                                   args.small_window, args.min_sv_sites, args.min_small_sites, args.fdr)]
    for s in summary:
        lines.append("- {group} {kind}: {windows_tested} windows; genome-wide share {genome_share}; dispersion {dispersion}; "
                     "hotspots {hot}, coldspots {cold}".format(**s))
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        order = [c for c in pl.LG]
        ends = collections.defaultdict(int)
        for (k, c, w), n in sites.items():
            ends[c] = max(ends[c], (w + 1) * size.get(k, args.small_window))
        offset, x0 = {}, 0
        for c in order:
            offset[c] = x0
            x0 += ends.get(c, 0)
        for grp in groups:
            fig, axes = plt.subplots(len(KINDS), 1, figsize=(15, 2.2 * len(KINDS)), sharex=True)
            for ax, k in zip(axes, KINDS):
                win = size.get(k, args.small_window)
                for i, c in enumerate(order):
                    if i % 2:
                        ax.axvspan(offset[c] / 1e6, (offset[c] + ends.get(c, 0)) / 1e6, color="#f0f0f0", lw=0)
                    lg = pl.LG[c]
                    if lg in pl.INVERSIONS:
                        a, b = pl.INVERSIONS[lg]
                        ax.axvspan((offset[c] + a * 1e6) / 1e6, (offset[c] + b * 1e6) / 1e6, color="#fdd49e", alpha=0.6, lw=0)
                pts = [(offset[c] + (w + 0.5) * win, math.log2(max(ratio, 1 / 16)), call)
                       for (c, w), n, x, ratio, z, pv, q, call in results.get((grp, k), []) if c in offset]
                for call, col, size_ in (("", "#9e9e9e", 3), ("cold", "#2166ac", 9), ("hot", "#b2182b", 9)):
                    sel = [pt for pt in pts if pt[2] == call]
                    ax.scatter([pt[0] / 1e6 for pt in sel], [pt[1] for pt in sel], s=size_, color=col, lw=0)
                ax.axhline(0, color="#555555", lw=0.6)
                ax.set_ylabel("{}\nlog2 ratio".format(k.upper() if k != "indel" else "indels"), fontsize=8)
                ax.spines[["top", "right"]].set_visible(False)
            axes[-1].set_xticks([(offset[c] + ends.get(c, 0) / 2) / 1e6 for c in order], [pl.LG[c] for c in order], fontsize=7, rotation=90)
            axes[0].set_title("{}: share of sites specific to the group, against its genome-wide share (red hot, blue cold, q < {})".format(grp, args.fdr), fontsize=9)
            for ext in ("png", "pdf"):
                fig.savefig(out / "species_windows_{}.{}".format(grp, ext), dpi=200, bbox_inches="tight")
            plt.close(fig)
    except ImportError:
        pass
    print((out / "summary.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
