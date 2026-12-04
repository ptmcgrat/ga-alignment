#!/usr/bin/env python3
"""Tables for the pangenome landscape (spec section 5, item 7; rewritten 2026-12-02 in zip 023, revised in zip 024).

Reads graph/<version>/<run>/out/<run>.sv.unzipped.gfa.gz (minigraph's raw SV graph, the run's first stage) and
variants/<run>.full.vcf.gz (the checked bubble file), twice; writes graph/<version>/<run>/landscape/<stamp>/:
  composition.tsv    per genome, from the SV graph's segment tags (SN, SR): rank, segments, bp, % of the graph's bp
  genomes.tsv        per genome-wide genome: called SV units and leaves; non-reference alleles by class
  sv_types.tsv, sv_lengths.tsv, sv_heatmap.tsv   SV alleles by class; by length bin, carrier count and class; a seeded
                     sample of SV units with each genome's length difference and the unit's carrier count
  sv_sites.tsv.gz, snv_sites.tsv.gz   allele index of the reference genome and every genome-wide genome ('.' missing)
  sites.tsv.gz       every counted site: SV units holding an SV allele and leaves holding SNV, indel or MNP alleles,
                     with REF's span on the reference (0-based, half-open) and the kinds it carries (zip 026)
                     at each SV unit with an SV allele, and at each biallelic SNV leaf: input for the distances
  spectrum.tsv       non-reference alleles by kind (snv, indel, mnp, sv) and carrier count
  groups.tsv         per species, ecogroup and subradiation: alleles (reference allele included) carried by no genome
                     outside the group, fixed (every member called and carrying) or private (not all), by kind
  groups_pairs.tsv   per species, SV alleles over every pair of its members: mean fixed and private per pair
  windows.tsv        per reference contig and 1 Mb window: SV units with an SV allele; leaves with each small kind
  summary.md
Units. Records of 1 Mb or more (REF) are never counted themselves: an SV unit is a record under 1 Mb that is top-level
(LV=0) or whose parent (PS) is a record of 1 Mb or more, so the variation inside the large inversion bubbles is kept; a
leaf is a record under 1 Mb that is no record's parent. SVs are counted at SV units; SNVs, indels and MNPs at leaves. A
unit or leaf counts if at least --min-called genome-wide non-reference genomes have a called allele.
Classes, per allele against REF: a length difference of >= 50 bp is an insertion or deletion, complete if the shorter
allele is a prefix or suffix of the longer, otherwise partial; a same-length allele of >= 50 bp whose core (shared ends
removed, >= 50 bp) is >= 90% identical to the reverse complement of REF's core is an inversion; a length difference of
1-49 bp is an indel; any other same-length change is an SNV (one base) or an MNP (several bases).
Read-only on its inputs; dry run by default; --go writes the folder.
"""
import argparse
import collections
import datetime
import gzip
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
SV = ("complete_deletion", "partial_deletion", "partial_insertion", "complete_insertion", "inversion")
SMALL = ("snv", "indel", "mnp")
CLASSES = SMALL + SV
# species code -> (ecogroup, subradiation), from the project's species_context.tsv
GROUPS = {"MZ": ("mbuna", "mbuna"), "AC": ("generalist", "ancestral_generalist"), "CV": ("utaka", "benthic"),
          "DT": ("diplotaxodon", "pelagic"), "MC": ("shallow_benthic", "benthic"), "RC": ("rhamphochromis", "pelagic"),
          "YH": ("deep_benthic", "benthic"), "AS": ("deep_benthic", "benthic")}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def cores(ref, alt):
    i, n = 0, min(len(ref), len(alt))
    while i < n and ref[i] == alt[i]:
        i += 1
    j = 0
    while j < n - i and ref[-1 - j] == alt[-1 - j]:
        j += 1
    return ref[i:len(ref) - j], alt[i:len(alt) - j]


def allele_class(ref, alt):
    d = len(alt) - len(ref)
    if d >= 50:
        return "complete_insertion" if alt.startswith(ref) or alt.endswith(ref) else "partial_insertion"
    if d <= -50:
        return "complete_deletion" if ref.startswith(alt) or ref.endswith(alt) else "partial_deletion"
    if d == 0 and len(ref) >= 50:
        rc, ac = cores(ref.upper(), alt.upper())
        if len(rc) >= 50:
            rev = rc.translate(COMP)[::-1]
            if sum(a == b for a, b in zip(ac, rev)) >= 0.9 * len(rc):
                return "inversion"
    if d:
        return "indel"
    return "snv" if len(ref) == 1 else "mnp"


def kind_of(cls):
    return "sv" if cls in SV else cls


def length_bin(diff):
    return "0" if diff == 0 else "{:.1f}".format(math.floor(math.log10(abs(diff)) * 10) / 10)


def composition(svgfa):
    seg, bp, rank = collections.Counter(), collections.Counter(), {}
    with gzip.open(svgfa, "rt") as fh:
        for line in fh:
            if not line.startswith("S\t"):
                continue
            f = line.rstrip("\n").split("\t")
            tags = dict(t.split(":", 2)[::2] for t in f[3:] if t.count(":") >= 2)
            sample = tags.get("SN", "?").split("#")[0]
            seg[sample] += 1
            bp[sample] += int(tags["LN"]) if "LN" in tags else len(f[2])
            rank[sample] = min(rank.get(sample, 10 ** 9), int(tags.get("SR", 10 ** 9)))
    total = sum(bp.values())
    return [{"genome": s, "rank": rank[s], "segments": seg[s], "bp": bp[s], "percent": "{:.3f}".format(100 * bp[s] / total)}
            for s in sorted(bp, key=lambda s: (rank[s], s))], total


def scan_structure(vcf):
    """First pass: the records that are some record's parent, and the records of 1 Mb or more."""
    parents, large = set(), set()
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if "PS=" in f[7]:
                parents.add(next(kv[3:] for kv in f[7].split(";") if kv.startswith("PS=")))
            if len(f[3]) >= 1_000_000:
                large.add(f[2])
    return parents, large


def specific(members, allg, kind, counter):
    for (level, name), idx in members.items():
        inside = set(idx)
        for a in {g for g in allg if g is not None}:
            if any(allg[j] == a for j in range(len(allg)) if j not in inside):
                continue
            carried = [allg[j] == a for j in idx]
            if any(carried):
                counter[(level, name, "fixed" if all(carried) else "private", kind)] += 1


def variants(vcf, reference, wide, min_called, heatmap_n, seed, parents, large, sites=None):
    rng = random.Random(seed)
    out = {"types": collections.Counter(), "lengths": collections.Counter(), "spectrum": collections.Counter(),
           "groups": collections.Counter(), "pairs": collections.Counter(), "windows": collections.Counter(),
           "heat": [], "units": 0, "leaves": 0, "large": len(large), "site_rows": 0}
    per, sv_sites, snv_sites, seen = {}, [], [], 0
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                cols = [i for i, s in enumerate(f) if i >= 9 and s in wide]
                names = [f[i] for i in cols]
                per = {n: collections.Counter() for n in names}
                members = collections.defaultdict(list)
                for k, n in enumerate([reference] + names):
                    sp = n.split("_")[0]
                    for label in (("species", sp),) + ((("ecogroup", GROUPS[sp][0]), ("subradiation", GROUPS[sp][1])) if sp in GROUPS else ()):
                        members[label].append(k)
                species = {name: idx for (level, name), idx in members.items() if level == "species" and len(idx) >= 2}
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
            classes = [None] + [allele_class(ref, a) for a in alts]
            allg = [0] + gts            # the reference genome carries REF
            window = (f[0], (int(f[1]) - 1) // 1_000_000)
            gt_text = ",".join("." if g is None else str(g) for g in allg)
            has_sv = unit and any(c in SV for c in classes[1:])
            small_kinds = [k for k in ("snv", "indel", "mnp") if leaf and k in classes[1:]]
            if sites is not None and (has_sv or small_kinds):
                start = int(f[1]) - 1
                sites.write("{}\t{}\t{}\t{}\n".format(f[0], start, start + len(ref), ",".join((["sv"] if has_sv else []) + small_kinds)))
                out["site_rows"] += 1
            if unit and any(c in SV for c in classes[1:]):
                out["units"] += 1
                out["windows"][window + ("sv",)] += 1
                for n, g in zip(names, gts):
                    if g is not None:
                        per[n]["called_units"] += 1
                        if g > 0 and classes[g] in SV:
                            per[n][classes[g]] += 1
                for k in range(1, len(alts) + 1):
                    c = sum(g == k for g in gts)
                    if c and classes[k] in SV:
                        out["types"][classes[k]] += 1
                        out["spectrum"][("sv", c)] += 1
                        out["lengths"][(length_bin(len(alts[k - 1]) - len(ref)), c, classes[k])] += 1
                specific(members, allg, "sv", out["groups"])
                for sp, idx in species.items():
                    for x in range(len(idx)):
                        for y in range(x + 1, len(idx)):
                            pair = (idx[x], idx[y])
                            for a in {allg[j] for j in pair if allg[j] is not None}:
                                if any(allg[j] == a for j in range(len(allg)) if j not in idx):
                                    continue
                                both = all(allg[j] == a for j in pair)
                                out["pairs"][(sp, "fixed" if both else "private")] += 1
                    out["pairs"][(sp, "pairs")] = len(idx) * (len(idx) - 1) // 2
                sv_sites.append((f[0], f[1], gt_text))
                seen += 1
                row = {"chrom": f[0], "pos": f[1], "carriers": sum(g is not None and g > 0 and classes[g] in SV for g in gts)}
                row.update({n: "NA" if g is None else len(([ref] + alts)[g]) - len(ref) for n, g in zip(names, gts)})
                if len(out["heat"]) < heatmap_n:
                    out["heat"].append(row)
                else:
                    j = rng.randrange(seen)
                    if j < heatmap_n:
                        out["heat"][j] = row
            if leaf:
                small = [c for c in classes[1:] if c in SMALL]
                if not small:
                    continue
                out["leaves"] += 1
                for kind in set(small):
                    out["windows"][window + (kind,)] += 1
                for n, g in zip(names, gts):
                    if g is not None:
                        per[n]["called_leaves"] += 1
                        if g > 0 and classes[g] in SMALL:
                            per[n][classes[g]] += 1
                for k in range(1, len(alts) + 1):
                    c = sum(g == k for g in gts)
                    if c and classes[k] in SMALL:
                        out["spectrum"][(classes[k], c)] += 1
                site_kind = "indel" if "indel" in small else ("mnp" if "mnp" in small else "snv")
                specific(members, allg, site_kind, out["groups"])
                if len(alts) == 1 and classes[1] == "snv":
                    snv_sites.append((f[0], f[1], gt_text))
    return out, names, per, sv_sites, snv_sites


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--exclude", action="append", default=None, help="left out of genome-wide tables (default: YH_LG10Y)")
    p.add_argument("--min-called", type=int, default=20)
    p.add_argument("--heatmap", type=int, default=5000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    samples = [line.split("\t")[0] for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    svgfa = folder / "out" / "{}.sv.unzipped.gfa.gz".format(args.run)
    vcf = folder / "variants" / "{}.full.vcf.gz".format(args.run)
    for f in (svgfa, vcf):
        if not f.exists():
            raise SystemExit("{} is missing".format(f))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "landscape" / stamp
    wide = [s for s in samples[1:] if s not in exclude]
    print("summarize_landscape.py: SV graph {} and bubble file {}; {} genome-wide genomes -> {}".format(svgfa.name, vcf.name, len(wide), out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    comp, total = composition(svgfa)
    parents, large = scan_structure(vcf)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp_sites = out.parent / ".{}.sites.tsv.gz".format(stamp)
    with gzip.open(tmp_sites, "wt") as sites:
        sites.write("#sites: SV units holding an SV allele and leaves holding SNV, indel or MNP alleles; "
                    "start and end are REF's span on the reference, 0-based and half-open\nchrom\tstart\tend\tkinds\n")
        res, names, per, sv_sites, snv_sites = variants(vcf, samples[0], set(wide), args.min_called, args.heatmap, args.seed, parents, large, sites)
    out.mkdir(parents=True)
    tmp_sites.rename(out / "sites.tsv.gz")
    pafkit.write_tsv(out / "composition.tsv", ["genome", "rank", "segments", "bp", "percent"], comp)
    pafkit.write_tsv(out / "genomes.tsv", ["genome", "called_units", "called_leaves"] + list(CLASSES),
                     [dict({"genome": n, "called_units": per[n]["called_units"], "called_leaves": per[n]["called_leaves"]}, **{c: per[n][c] for c in CLASSES}) for n in names])
    pafkit.write_tsv(out / "sv_types.tsv", ["class", "alleles"], [{"class": c, "alleles": res["types"][c]} for c in SV])
    pafkit.write_tsv(out / "sv_lengths.tsv", ["log10_length_bin", "carriers", "class", "alleles"],
                     [{"log10_length_bin": b, "carriers": c, "class": t, "alleles": v} for (b, c, t), v in sorted(res["lengths"].items())])
    pafkit.write_tsv(out / "sv_heatmap.tsv", ["chrom", "pos", "carriers"] + names, res["heat"])
    pafkit.write_tsv(out / "spectrum.tsv", ["kind", "carriers", "alleles"], [{"kind": k, "carriers": c, "alleles": v} for (k, c), v in sorted(res["spectrum"].items())])
    pafkit.write_tsv(out / "groups.tsv", ["level", "group", "status", "kind", "alleles"],
                     [{"level": a, "group": b, "status": s, "kind": k, "alleles": v} for (a, b, s, k), v in sorted(res["groups"].items())])
    pafkit.write_tsv(out / "windows.tsv", ["chrom", "window_mb", "kind", "sites"],
                     [{"chrom": c, "window_mb": w, "kind": k, "sites": v} for (c, w, k), v in sorted(res["windows"].items())])
    pafkit.write_tsv(out / "groups_pairs.tsv", ["species", "pairs", "mean_fixed_per_pair", "mean_private_per_pair"],
                     [{"species": sp, "pairs": res["pairs"][(sp, "pairs")],
                       "mean_fixed_per_pair": "{:.1f}".format(res["pairs"][(sp, "fixed")] / res["pairs"][(sp, "pairs")]),
                       "mean_private_per_pair": "{:.1f}".format(res["pairs"][(sp, "private")] / res["pairs"][(sp, "pairs")])}
                      for sp in sorted({k[0] for k in res["pairs"]}) if res["pairs"][(sp, "pairs")]])
    for name, rows in (("sv_sites.tsv.gz", sv_sites), ("snv_sites.tsv.gz", snv_sites)):
        with gzip.open(out / name, "wt") as fh:
            fh.write("#genomes\t" + ",".join([samples[0]] + names) + "\nchrom\tpos\talleles\n")
            for r in rows:
                fh.write("\t".join(r) + "\n")
    ref_bp = comp[0]["bp"] if comp else 0
    lines = ["# Pangenome landscape tables", "",
             "- SV graph ({}): {:,} bp; reference {}: {:,} bp ({:.2f}%); extra {:,} bp = {:.2f}% relative to the reference".format(
                 svgfa.name, total, comp[0]["genome"], ref_bp, 100 * ref_bp / total, total - ref_bp, 100 * (total - ref_bp) / ref_bp),
             "- SV units: {:,}; leaves with SNVs, indels or MNPs: {:,}; records of 1 Mb or more, counted through their children: {}".format(res["units"], res["leaves"], res["large"]),
             "- SV alleles: {}".format(", ".join("{} {:,}".format(c, res["types"][c]) for c in SV)),
             "- genome-wide genomes: {} (excluded: {})".format(len(names), ", ".join(sorted(exclude)) or "none"),
             "- heatmap: {} SV sites (seed {})".format(len(res["heat"]), args.seed)]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[2:]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
