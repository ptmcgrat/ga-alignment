#!/usr/bin/env python3
"""Group-specific variant density along the genome (proposal A; spec section 5, item 10; zips 027, 028).

Sites are the landscape's counted sites (SV units holding an SV allele; leaves holding SNV, indel or MNP alleles; at
least --min-called genome-wide genomes called). Groups: the species, and groups of species (deep benthic YH+AS;
benthic CV+MC+YH+AS; pelagic DT+RC; deep water YH+DT and YH+AS+DT, after Malinsky et al. 2018's shared depth
signal). An allele state is specific to a group when the group carries it and no genome outside it does (the reference
carries REF and counts as MZ); a group of species needs the state in at least two of its species. SV states match by
length (--sv-match length: the same kind of change, inversion or not, lengths within 5% or 10 bp); small variants match
exactly. Three measures per site and group: any (a specific state), fixed (a specific state carried by every genome of
the group's species, all of them called), polymorphic (a specific state that is not fixed).

Windows: --sv-window bp for SVs, --small-window bp for SNVs, indels and MNPs. Windows less than --min-callable callable
(bases covered by primary alignments of at least --min-called genomes, as in Fig. 6A) are flagged and left out of the
tests. Each window with enough sites is tested against the group's genome-wide share: quasi-binomial, with the
dispersion estimated robustly (--dispersion robust: the median squared Pearson residual over its median under the
null, at least 1) or by Pearson's statistic; two-sided; Benjamini-Hochberg q per measure, group and kind. Regions
(the published inversions, the LG5 W region, the LG10 MSY, and any in --regions) are tested as a whole against every
stretch of the same number of windows around the genome (circular shifts), which respects correlation between
neighbouring windows. Runs: at least --run-min adjacent windows all at or above --run-ratio times the group's share,
or at or below its inverse. Catalogue: adjacent hot windows merged, with the protein-coding genes inside and the
group's fixed sites by gene feature; fixed_sites.tsv.gz lists every fixed site with its feature and gene.

Writes graph/<version>/<run>/species_windows/<stamp>/: windows.tsv.gz, summary.tsv, region_tests.tsv, runs.tsv,
catalogue.tsv, fixed_sites.tsv.gz, summary.md and figures. Dry run by default; --go runs it.
"""
import argparse
import bisect
import collections
import datetime
import gzip
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402
import summarize_landscape as sl  # noqa: E402
import plot_landscape as pl  # noqa: E402
import feature_density as fd  # noqa: E402
import gene_conservation as gc  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
KINDS = ("sv", "indel", "snv", "mnp")
MEASURES = ("any", "fixed", "polymorphic")
MULTI = {"deep_benthic": ("YH", "AS"), "benthic": ("CV", "MC", "YH", "AS"), "pelagic": ("DT", "RC"),
         "deep_water": ("YH", "DT"), "deep_water_AS": ("YH", "AS", "DT")}
CHI2_1_MEDIAN = 0.45493642311957283


def same_state(a, b):
    return a[0] == b[0] and abs(a[1] - b[1]) <= max(10, 0.05 * max(a[1], b[1]))


def specific_groups(species):
    if len(species) == 1:
        return list(species)
    return [g for g, members in MULTI.items() if species <= set(members)]


def scan(vcf, reference, wide, min_called, parents, large, sv_match, sv_win, small_win):
    """Sites per (kind, chrom, window); counts per (measure, group, kind, chrom, window); fixed sites per (group, kind)."""
    sites, counts, fixed = collections.Counter(), collections.Counter(), collections.defaultdict(list)
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                cols = [i for i, s in enumerate(f) if i >= 9 and s in wide]
                spp = [reference.split("_")[0]] + [f[i].split("_")[0] for i in cols]
                members = collections.defaultdict(set)
                for gi, s in enumerate(spp):
                    members[s].add(gi)
                for g, ms in MULTI.items():
                    members[g] = set().union(*(members[s] for s in ms if s in members)) if any(s in members for s in ms) else set()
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
            called = {gi for gi, g in enumerate(allg) if g is not None}
            gen = collections.defaultdict(set)
            for gi, g in enumerate(allg):
                if g is not None:
                    gen[g].add(gi)
            start = int(f[1]) - 1
            end = start + len(ref)

            def credit(states, kinds_of, window):
                hits = collections.defaultdict(set)
                for a, genomes in states.items():
                    species = {spp[gi] for gi in genomes}
                    for grp in specific_groups(species):
                        whole = members[grp]
                        measure = "fixed" if whole <= called and whole <= genomes else "polymorphic"
                        for k in kinds_of(a):
                            hits[(grp, k)].add(measure)
                for (grp, k), ms in hits.items():
                    counts[("any", grp, k) + window] += 1
                    for m in ms:
                        counts[(m, grp, k) + window] += 1
                    if "fixed" in ms:
                        fixed[(grp, k)].append((f[0], start, end))

            if has_sv:
                w = (f[0], start // sv_win)
                sites[("sv",) + w] += 1
                if sv_match == "length":
                    seqs = [ref] + alts
                    state = {a: ("inv" if classes[a] == "inversion" else "len", len(seqs[a])) for a in gen}
                    merged = {a: set().union(*(gen[b] for b in gen if same_state(state[a], state[b]))) for a in gen}
                else:
                    merged = gen
                credit(merged, lambda a: ["sv"], w)
            if small:
                w = (f[0], start // small_win)
                for k in small:
                    sites[(k,) + w] += 1
                credit(gen, lambda a: small if a == 0 else [c for c in (classes[a],) if c in small], w)
    return sites, counts, fixed


def window_callable(mask, size):
    """{(chrom, window): callable fraction} for windows of `size` bp."""
    out = collections.defaultdict(float)
    for chrom, ivs in mask.items():
        for a, b in ivs:
            w = a // size
            while w * size < b:
                lo, hi = max(a, w * size), min(b, (w + 1) * size)
                out[(chrom, w)] += (hi - lo) / size
                w += 1
    return out


def bh(pvalues):
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    q, running = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        q[i] = running
    return q


def test_windows(rows, fdr, dispersion="robust"):
    """rows: [(window, n, x)] -> (share, phi, [[window, n, x, ratio, z, p, q, call]])."""
    N, X = sum(r[1] for r in rows), sum(r[2] for r in rows)
    if not rows or N == 0 or X in (0, N):
        return (X / N if N else 0.0), None, []
    p = X / N
    resid2 = [(x - n * p) ** 2 / (n * p * (1 - p)) for _, n, x in rows]
    if dispersion == "robust":
        phi = max(1.0, statistics.median(resid2) / CHI2_1_MEDIAN)
    else:
        phi = max(1.0, sum(resid2) / max(len(rows) - 1, 1))
    out = []
    for w, n, x in rows:
        z = (x - n * p) / math.sqrt(phi * n * p * (1 - p))
        out.append([w, n, x, (x / n) / p, z, math.erfc(abs(z) / math.sqrt(2))])
    for r, q in zip(out, bh([r[5] for r in out])):
        r += [q, ("hot" if r[3] > 1 else "cold") if q < fdr else ""]
    return p, phi, out


def region_test(ns, xs, inside, share):
    """Region share against every circular stretch of as many windows; ns, xs in genome order, inside a set of indices."""
    W, k = len(ns), len(inside)
    if not k or not W or share <= 0:
        return None
    N, X = sum(ns[i] for i in inside), sum(xs[i] for i in inside)
    if N == 0:
        return None
    dev = lambda x, n: abs(math.log(max(x / n / share, 1e-9))) if n else 0.0
    obs = dev(X, N)
    cn, cx = [0], [0]
    for i in range(2 * W):
        cn.append(cn[-1] + ns[i % W])
        cx.append(cx[-1] + xs[i % W])
    extreme = sum(1 for s in range(W) if dev(cx[s + k] - cx[s], cn[s + k] - cn[s]) >= obs - 1e-12)
    return N, X, (X / N) / share, extreme / W


def runs(tested, share, ratio, minimum):
    """Runs of adjacent tested windows (same chromosome, consecutive) all >= ratio or all <= 1/ratio."""
    out, cur = [], []
    def close():
        if len(cur) >= minimum:
            n, x = sum(r[1] for r in cur), sum(r[2] for r in cur)
            out.append((cur[0][0][0], cur[0][0][1], cur[-1][0][1], len(cur), "high" if cur[0][3] >= 1 else "low", (x / n) / share))
    for r in tested:
        side = 1 if r[3] >= ratio else (-1 if r[3] <= 1 / ratio else 0)
        if cur and (side == 0 or r[0][0] != cur[-1][0][0] or r[0][1] != cur[-1][0][1] + 1 or (1 if cur[-1][3] >= 1 else -1) != side):
            close()
            cur = []
        if side:
            cur.append(r)
    close()
    return out


def merge_hot(tested):
    """Adjacent hot windows (same chromosome, consecutive) merged: [(chrom, first, last, [rows])]."""
    out = []
    for r in tested:
        if r[7] != "hot":
            continue
        if out and out[-1][0] == r[0][0] and out[-1][2] + 1 == r[0][1]:
            out[-1][2] = r[0][1]
            out[-1][3].append(r)
        else:
            out.append([r[0][0], r[0][1], r[0][1], [r]])
    return out


class Annotation:
    """Protein-coding genes and Quah et al.'s feature classes, for labelling sites and regions."""

    def __init__(self, gff):
        self.genes = gc.genes_from_gff(gff) if gff else {}
        feats, _ = fd.gene_features(gff) if gff else ({c: {} for c in fd.CLASSES[:-1]}, 0)
        chroms = {c for g in self.genes.values() for c in [g[1]]} | {c for v in feats.values() for c in v}
        self.segs = {c: fd.paint(feats, c) for c in chroms}
        self.starts = {c: [s[0] for s in v] for c, v in self.segs.items()}
        by = collections.defaultdict(list)
        for gid, (name, c, s, e, _) in self.genes.items():
            by[c].append((s - 2000, e + 2000, gid, name))
        self.by = {c: sorted(v) for c, v in by.items()}
        self.gstarts = {c: [g[0] for g in v] for c, v in self.by.items()}
        self.span = {c: max(g[1] - g[0] for g in v) for c, v in self.by.items()}

    def feature(self, chrom, start, end):
        if chrom not in self.segs:
            return "intergenic"
        segs, starts = self.segs[chrom], self.starts[chrom]
        i = bisect.bisect_right(starts, start) - 1
        best = len(fd.CLASSES) - 1
        while i < len(segs) and segs[i][0] < max(end, start + 1):
            best = min(best, segs[i][2])
            i += 1
        return fd.CLASSES[best]

    def genes_in(self, chrom, start, end):
        """Genes whose body, widened by 2 kb either side, overlaps [start, end); by binary search."""
        if chrom not in self.by:
            return []
        genes, starts = self.by[chrom], self.gstarts[chrom]
        lo, hi = bisect.bisect_left(starts, start - self.span[chrom]), bisect.bisect_left(starts, end)
        return [(gid, name) for s, e, gid, name in genes[lo:hi] if e > start]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--pairwise-version", default="PW_v1")
    p.add_argument("--preset", default="asm5")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--annotation", type=Path)
    p.add_argument("--regions", type=Path, help="extra regions: name, chrom (NC_ name or LG name), start, end (bp)")
    p.add_argument("--exclude", action="append", default=None, help="left out (default: YH_LG10Y)")
    p.add_argument("--min-called", type=int, default=20)
    p.add_argument("--sv-match", choices=("length", "exact"), default="length")
    p.add_argument("--sv-window", type=int, default=1_000_000)
    p.add_argument("--small-window", type=int, default=100_000)
    p.add_argument("--min-sv-sites", type=int, default=20)
    p.add_argument("--min-small-sites", type=int, default=50)
    p.add_argument("--min-callable", type=float, default=0.5)
    p.add_argument("--test-flagged", action="store_true", help="test flagged windows too")
    p.add_argument("--dispersion", choices=("robust", "pearson"), default="robust")
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--run-min", type=int, default=3)
    p.add_argument("--run-ratio", type=float, default=1.5)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    scratch = Path(args.scratch).expanduser()
    folder = scratch / "graph" / args.version / args.run
    seq = [line.split("\t") for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    samples = [s[0] for s in seq]
    annotation = args.annotation or (Path(seq[0][1]).parent / "annotation.gff3.gz" if len(seq[0]) > 1 else None)
    vcf = folder / "variants" / "{}.full.vcf.gz".format(args.run)
    wide = [s for s in samples[1:] if s not in exclude]
    pw = scratch / "pairwise" / args.pairwise_version
    pafs = [pw / m["paf"] for m in pafkit.read_manifest(pw) if m["direction"] == "forward" and m["preset"] == args.preset
            and m["query_id"] in wide and m["exit_status"] == "0"] if (pw / "manifest.tsv").exists() else []
    if not vcf.exists() or len(pafs) != len(wide):
        raise SystemExit("missing input: {} ({}); PAFs {} of {}".format(vcf, vcf.exists(), len(pafs), len(wide)))
    species = sorted({s.split("_")[0] for s in [samples[0]] + wide})
    groups = species + [g for g, m in MULTI.items() if sum(s in species for s in m) >= 2]
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "species_windows" / stamp
    have_annotation = annotation is not None and Path(annotation).exists()
    print("species_windows.py: {}; {} genome-wide genomes; groups {}; SV states matched by {}; windows {:,} and {:,} bp; "
          "callable at least {} of each window; dispersion {}; annotation {} -> {}".format(
              vcf.name, len(wide), ", ".join(groups), args.sv_match, args.sv_window, args.small_window, args.min_callable,
              args.dispersion, annotation if have_annotation else "(none: no genes in the catalogue)", out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    parents, large = sl.scan_structure(vcf)
    sites, counts, fixed = scan(vcf, samples[0], set(wide), args.min_called, parents, large, args.sv_match, args.sv_window, args.small_window)
    mask = fd.callable_mask(pafs, args.min_called)
    size = {k: (args.sv_window if k == "sv" else args.small_window) for k in KINDS}
    minimum = {k: (args.min_sv_sites if k == "sv" else args.min_small_sites) for k in KINDS}
    callable_frac = {k: window_callable(mask, size[k]) for k in ("sv", "snv")}
    cfrac = lambda k, c, w: callable_frac["sv" if k == "sv" else "snv"].get((c, w), 0.0)
    order = {c: i for i, c in enumerate(pl.LG)}
    key = lambda cw: (order.get(cw[0], len(order)), cw[0], cw[1])
    ann = Annotation(annotation) if have_annotation else None
    chrom_of = {lg: c for c, lg in pl.LG.items()}
    regions = [("inversion " + lg, chrom_of.get(lg), int(a * 1e6), int(b * 1e6)) for lg, (a, b) in pl.INVERSIONS.items()]
    regions += [("LG5 W region", chrom_of.get("LG5"), int(pl.W_LG5[0] * 1e6), int(pl.W_LG5[1] * 1e6)),
                ("LG10 MSY", chrom_of.get(pl.MSY[0]), int(pl.MSY[1] * 1e6), int(pl.MSY[2] * 1e6))]
    if args.regions:
        for r in pafkit.read_table(args.regions):
            regions.append((r["name"], chrom_of.get(r["chrom"], r["chrom"]), int(r["start"]), int(r["end"])))
    out.mkdir(parents=True)
    wrows, summary, rtests, runrows, catalogue, results = [], [], [], [], [], {}
    for m in MEASURES:
        for grp in groups:
            for k in KINDS:
                allw = sorted(((c, w), n) for (kk, c, w), n in sites.items() if kk == k)
                allw.sort(key=lambda t: key(t[0]))
                rows, flagged = [], 0
                for (c, w), n in allw:
                    x = counts.get((m, grp, k, c, w), 0)
                    frac = cfrac(k, c, w)
                    flag = frac < args.min_callable
                    flagged += flag
                    if n >= minimum[k] and (args.test_flagged or not flag):
                        rows.append(((c, w), n, x))
                    else:
                        wrows.append({"measure": m, "group": grp, "kind": k, "chrom": c, "start": w * size[k], "end": (w + 1) * size[k],
                                      "sites": n, "specific": x, "share": "{:.5f}".format(x / n), "callable": "{:.2f}".format(frac),
                                      "flag": int(flag), "ratio": "", "z": "", "p": "", "q": "", "call": "untested"})
                share, phi, tested = test_windows(rows, args.fdr, args.dispersion)
                results[(m, grp, k)] = (share, tested)
                for (c, w), n, x, ratio, z, pv, q, call in tested:
                    wrows.append({"measure": m, "group": grp, "kind": k, "chrom": c, "start": w * size[k], "end": (w + 1) * size[k],
                                  "sites": n, "specific": x, "share": "{:.5f}".format(x / n), "callable": "{:.2f}".format(cfrac(k, c, w)),
                                  "flag": int(cfrac(k, c, w) < args.min_callable), "ratio": "{:.4f}".format(ratio), "z": "{:.3f}".format(z),
                                  "p": "{:.3g}".format(pv), "q": "{:.3g}".format(q), "call": call})
                ns, xs = [r[1] for r in tested], [r[2] for r in tested]
                for name, c, a, b in regions:
                    inside = {i for i, r in enumerate(tested) if r[0][0] == c and r[0][1] * size[k] < b and (r[0][1] + 1) * size[k] > a}
                    res = region_test(ns, xs, inside, share)
                    if res:
                        rtests.append({"measure": m, "group": grp, "kind": k, "region": name, "windows": len(inside), "sites": res[0],
                                       "specific": res[1], "ratio": "{:.3f}".format(res[2]), "p_shift": "{:.4f}".format(res[3])})
                for c, first, last, nwin, side, ratio in runs(tested, share, args.run_ratio, args.run_min):
                    runrows.append({"measure": m, "group": grp, "kind": k, "chrom": c, "start": first * size[k], "end": (last + 1) * size[k],
                                    "windows": nwin, "direction": side, "ratio": "{:.3f}".format(ratio)})
                if m != "polymorphic":
                    fx = sorted(fixed.get((grp, k), [])) if m == "fixed" else []
                    fx_by = collections.defaultdict(list)
                    for site in fx:
                        fx_by[site[0]].append(site)
                    fx_starts = {c: [t[1] for t in v] for c, v in fx_by.items()}
                    for c, first, last, rws in merge_hot(tested):
                        a, b = first * size[k], (last + 1) * size[k]
                        genes = ann.genes_in(c, a, b) if ann else []
                        st = fx_starts.get(c, [])
                        inreg = fx_by.get(c, [])[bisect.bisect_left(st, a):bisect.bisect_left(st, b)]
                        feats = collections.Counter(ann.feature(*s) for s in inreg) if ann else collections.Counter()
                        n, x = sum(r[1] for r in rws), sum(r[2] for r in rws)
                        catalogue.append({"measure": m, "group": grp, "kind": k, "chrom": c, "lg": pl.LG.get(c, c), "start": a, "end": b,
                                          "windows": len(rws), "sites": n, "specific": x, "ratio": "{:.3f}".format((x / n) / share),
                                          "min_q": "{:.3g}".format(min(r[6] for r in rws)), "genes": len(genes),
                                          "gene_names": ",".join(g[1] for g in genes[:30]) + (",..." if len(genes) > 30 else ""),
                                          "fixed_sites": len(inreg), "fixed_exon": feats["exon"], "fixed_utr": feats["5UTR"] + feats["3UTR"],
                                          "fixed_intron": feats["intron"], "fixed_flank": feats["upstream"] + feats["downstream"],
                                          "fixed_intergenic": feats["intergenic"]})
                summary.append({"measure": m, "group": grp, "kind": k, "windows_tested": len(tested), "flagged": flagged,
                                "sites": sum(r[1] for r in rows), "specific": sum(r[2] for r in rows), "genome_share": "{:.5f}".format(share),
                                "dispersion": "{:.2f}".format(phi) if phi else "NA",
                                "hot": sum(1 for r in tested if r[7] == "hot"), "cold": sum(1 for r in tested if r[7] == "cold")})
    cols = ["measure", "group", "kind", "chrom", "start", "end", "sites", "specific", "share", "callable", "flag", "ratio", "z", "p", "q", "call"]
    with gzip.open(out / "windows.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n" + "".join("\t".join(str(r[c]) for c in cols) + "\n" for r in wrows))
    pafkit.write_tsv(out / "summary.tsv", list(summary[0]), summary)
    pafkit.write_tsv(out / "region_tests.tsv", ["measure", "group", "kind", "region", "windows", "sites", "specific", "ratio", "p_shift"], rtests)
    pafkit.write_tsv(out / "runs.tsv", ["measure", "group", "kind", "chrom", "start", "end", "windows", "direction", "ratio"], runrows)
    pafkit.write_tsv(out / "catalogue.tsv", ["measure", "group", "kind", "chrom", "lg", "start", "end", "windows", "sites", "specific", "ratio",
                                             "min_q", "genes", "gene_names", "fixed_sites", "fixed_exon", "fixed_utr", "fixed_intron",
                                             "fixed_flank", "fixed_intergenic"], catalogue)
    with gzip.open(out / "fixed_sites.tsv.gz", "wt") as fh:
        fh.write("group\tkind\tchrom\tstart\tend\tfeature\tgenes\n")
        for (grp, k), lst in sorted(fixed.items()):
            for c, s, e in sorted(lst):
                genes = ann.genes_in(c, s, max(e, s + 1)) if ann else []
                fh.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(grp, k, c, s, e, ann.feature(c, s, e) if ann else "",
                                                               ",".join("{}:{}".format(g, n) for g, n in genes[:5])))
    lines = ["# Group-specific variant density", "", "- {}; {} genome-wide genomes; SV states matched by {}; windows {:,} and {:,} bp; "
             "minimum sites {} and {}; callable at least {}; dispersion {}; q < {}; regions {}".format(
                 vcf.name, len(wide), args.sv_match, args.sv_window, args.small_window, args.min_sv_sites, args.min_small_sites,
                 args.min_callable, args.dispersion, args.fdr, len(regions))]
    for s in summary:
        lines.append("- {measure} {group} {kind}: {windows_tested} windows ({flagged} flagged); genome-wide share {genome_share}; "
                     "dispersion {dispersion}; hotspots {hot}, coldspots {cold}".format(**s))
    sig = [r for r in rtests if float(r["p_shift"]) < 0.05]
    lines.append("- regions differing from the genome (shift p < 0.05): {} of {}".format(len(sig), len(rtests)))
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        ends = collections.defaultdict(int)
        for (k, c, w), n in sites.items():
            ends[c] = max(ends[c], (w + 1) * size[k])
        offset, x0 = {}, 0
        for c in pl.LG:
            offset[c] = x0
            x0 += ends.get(c, 0)
        flagged_set = {(r["measure"], r["group"], r["kind"], r["chrom"], r["start"]) for r in wrows if r["flag"]}
        for m in ("fixed", "any"):
            for grp in groups:
                fig, axes = plt.subplots(len(KINDS), 1, figsize=(15, 2.2 * len(KINDS)), sharex=True)
                for ax, k in zip(axes, KINDS):
                    for i, c in enumerate(pl.LG):
                        if i % 2:
                            ax.axvspan(offset[c] / 1e6, (offset[c] + ends.get(c, 0)) / 1e6, color="#f0f0f0", lw=0)
                        if pl.LG[c] in pl.INVERSIONS:
                            a, b = pl.INVERSIONS[pl.LG[c]]
                            ax.axvspan((offset[c] + a * 1e6) / 1e6, (offset[c] + b * 1e6) / 1e6, color="#fdd49e", alpha=0.6, lw=0)
                    share, tested = results[(m, grp, k)]
                    pts = [(offset[c] + (w + 0.5) * size[k], math.log2(max(r[3], 1 / 16)), r[7]) for r in tested for (c, w) in [r[0]] if c in offset]
                    for call, col, s_ in (("", "#9e9e9e", 3), ("cold", "#2166ac", 10), ("hot", "#b2182b", 10)):
                        sel = [pt for pt in pts if pt[2] == call]
                        ax.scatter([pt[0] / 1e6 for pt in sel], [pt[1] for pt in sel], s=s_, color=col, lw=0)
                    fl = [(offset[r["chrom"]] + (r["start"] + size[k] / 2)) / 1e6 for r in wrows
                          if r["measure"] == m and r["group"] == grp and r["kind"] == k and r["flag"] and r["chrom"] in offset]
                    ax.scatter(fl, [-4.6] * len(fl), s=4, marker="|", color="#bdbdbd")
                    ax.axhline(0, color="#555555", lw=0.6)
                    ax.set_ylim(-4.9, max(2.5, max([pt[1] for pt in pts], default=0) + 0.3))
                    ax.set_yticks([-4, -2, 0, 2], ["none", "-2", "0", "2"], fontsize=7)
                    ax.set_ylabel("{}\nlog2 ratio".format(k.upper() if k != "indel" else "indels"), fontsize=8)
                    ax.spines[["top", "right"]].set_visible(False)
                axes[-1].set_xticks([(offset[c] + ends.get(c, 0) / 2) / 1e6 for c in pl.LG], [pl.LG[c] for c in pl.LG], fontsize=7, rotation=90)
                axes[0].set_title("{}, {} states: share of sites specific to the group against its genome-wide share (red hot, blue cold, q < {}; "
                                  "ticks at the bottom: flagged windows, under {:.0%} callable)".format(grp, m, args.fdr, args.min_callable), fontsize=8)
                for ext in ("png", "pdf"):
                    fig.savefig(out / "species_windows_{}_{}.{}".format(m, grp, ext), dpi=200, bbox_inches="tight")
                plt.close(fig)
            names = [r[0] for r in regions]
            fig, axes = plt.subplots(1, len(KINDS), figsize=(4.2 * len(KINDS), 0.32 * len(groups) + 2.4), sharey=True)
            for ax, k in zip(axes, KINDS):
                look = {(r["group"], r["region"]): r for r in rtests if r["measure"] == m and r["kind"] == k}
                grid = [[math.log2(max(float(look[(g, n)]["ratio"]), 1 / 16)) if (g, n) in look else float("nan") for n in names] for g in groups]
                im = ax.imshow(grid, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
                for i, g in enumerate(groups):
                    for j, n in enumerate(names):
                        if (g, n) in look and float(look[(g, n)]["p_shift"]) < 0.05:
                            ax.text(j, i, "*", ha="center", va="center", fontsize=9)
                ax.set_xticks(range(len(names)), names, rotation=60, ha="right", fontsize=7)
                ax.set_yticks(range(len(groups)), groups, fontsize=7)
                ax.set_title(k.upper() if k != "indel" else "indels", fontsize=9)
            fig.colorbar(im, ax=axes, shrink=0.6, label="log2 region share / genome-wide share (* shift p < 0.05)")
            for ext in ("png", "pdf"):
                fig.savefig(out / "regions_{}.{}".format(m, ext), dpi=200, bbox_inches="tight")
            plt.close(fig)
    except ImportError:
        pass
    print((out / "summary.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
