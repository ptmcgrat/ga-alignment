#!/usr/bin/env python3
"""Tables for the pangenome landscape (spec section 5, item 7; rewritten 2026-12-02, replacing zip 021's version).

Reads graph/<version>/<run>/out/<run>.sv.unzipped.gfa.gz (minigraph's raw SV graph, the run's first stage) and
variants/<run>.full.vcf.gz (the checked bubble file); writes graph/<version>/<run>/landscape/<stamp>/:
  composition.tsv     per genome, from the SV graph's segment tags (SN, SR): rank, segments, bp, % of the graph's bp
  genomes.tsv         per genome-wide genome: called sites; non-reference alleles by class
  sv_types.tsv        SV alleles by class         sv_lengths.tsv   by length bin, carrier count and class
  sv_heatmap.tsv      length differences at up to --heatmap random SV sites (seeded), with their carrier counts
  sv_presence.tsv.gz  each SV allele: carriers and missing genomes, as bit masks over genomes.tsv's order
  spectrum.tsv        non-reference alleles by kind (snv, small, sv) and carrier count
  groups.tsv          per species, ecogroup and subradiation: alleles (the reference allele included) carried by no
                      genome outside the group, fixed (every member called and carrying) or private (not all), by kind
  windows.tsv         per reference contig and 1 Mb window: sites with an SNV, small or SV allele
  summary.md
Sites: top-level records (LV=0) with REF < 1 Mb (the inversion bubbles are left out), called in at least --min-called
genome-wide non-reference genomes. Allele classes, against REF: a length difference of >= 50 bp is an insertion or
deletion, complete if the shorter allele is a prefix or suffix of the longer, otherwise partial; a same-length allele
of >= 50 bp whose core (shared ends removed, >= 50 bp) is >= 90% identical to the reverse complement of REF's core is an
inversion; anything else is small, or an SNV if both alleles are one base. A site's kind is sv if it has an SV allele,
snv if every allele is one base, otherwise small. Read-only on its inputs; dry run by default; --go writes the folder.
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
CLASSES = ("snv", "small") + SV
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
    return "snv" if len(ref) == 1 and len(alt) == 1 else "small"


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


def variants(vcf, reference, wide, min_called, heatmap_n, seed):
    rng = random.Random(seed)
    out = {"types": collections.Counter(), "lengths": collections.Counter(), "spectrum": collections.Counter(),
           "groups": collections.Counter(), "windows": collections.Counter(), "heat": [], "large": 0, "sites": 0}
    per = {}
    presence = []
    seen = 0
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
                continue
            if "LV=" in f[7] and "LV=0" not in f[7].split(";"):
                continue
            ref, alts = f[3], f[4].split(",")
            if len(ref) >= 1_000_000:
                out["large"] += 1
                continue
            gts = []
            for i in cols:
                g = f[i].split(":", 1)[0].replace("|", "/").split("/")[0]
                gts.append(None if g == "." else int(g))
            if sum(g is not None for g in gts) < min_called:
                continue
            out["sites"] += 1
            classes = [None] + [allele_class(ref, a) for a in alts]
            site_kind = "sv" if any(c in SV for c in classes[1:]) else ("snv" if len(ref) == 1 and all(len(a) == 1 for a in alts) else "small")
            out["windows"][(f[0], (int(f[1]) - 1) // 1_000_000, site_kind)] += 1
            for n, g in zip(names, gts):
                if g is not None:
                    per[n]["called"] += 1
                    if g > 0:
                        per[n][classes[g]] += 1
            sv_here = False
            for k in range(1, len(alts) + 1):
                carriers = [g == k for g in gts]
                c = sum(carriers)
                if not c:
                    continue
                out["spectrum"][(kind_of(classes[k]), c)] += 1
                if classes[k] in SV:
                    sv_here = True
                    out["types"][classes[k]] += 1
                    out["lengths"][(length_bin(len(alts[k - 1]) - len(ref)), c, classes[k])] += 1
                    presence.append((f[0], f[1], k, classes[k], len(alts[k - 1]) - len(ref),
                                     sum(1 << j for j, x in enumerate(carriers) if x), sum(1 << j for j, g in enumerate(gts) if g is None)))
            allg = [0] + gts            # the reference genome carries REF
            for (level, name), idx in members.items():
                inside = set(idx)
                for a in {g for g in allg if g is not None}:
                    if any(allg[j] == a for j in range(len(allg)) if j not in inside):
                        continue
                    carried = [allg[j] == a for j in idx]
                    if not any(carried):
                        continue
                    status = "fixed" if all(carried) else "private"
                    out["groups"][(level, name, status, site_kind)] += 1
            if sv_here:
                seen += 1
                row = {"chrom": f[0], "pos": f[1], "carriers": sum(g is not None and g > 0 and classes[g] in SV for g in gts)}
                row.update({n: "NA" if g is None else len(([ref] + alts)[g]) - len(ref) for n, g in zip(names, gts)})
                if len(out["heat"]) < heatmap_n:
                    out["heat"].append(row)
                else:
                    j = rng.randrange(seen)
                    if j < heatmap_n:
                        out["heat"][j] = row
    return out, names, per, presence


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
    res, names, per, presence = variants(vcf, samples[0], set(wide), args.min_called, args.heatmap, args.seed)
    out.mkdir(parents=True)
    pafkit.write_tsv(out / "composition.tsv", ["genome", "rank", "segments", "bp", "percent"], comp)
    pafkit.write_tsv(out / "genomes.tsv", ["genome", "called"] + list(CLASSES), [dict({"genome": n, "called": per[n]["called"]}, **{c: per[n][c] for c in CLASSES}) for n in names])
    pafkit.write_tsv(out / "sv_types.tsv", ["class", "alleles"], [{"class": c, "alleles": res["types"][c]} for c in SV])
    pafkit.write_tsv(out / "sv_lengths.tsv", ["log10_length_bin", "carriers", "class", "alleles"],
                     [{"log10_length_bin": b, "carriers": c, "class": t, "alleles": v} for (b, c, t), v in sorted(res["lengths"].items())])
    pafkit.write_tsv(out / "sv_heatmap.tsv", ["chrom", "pos", "carriers"] + names, res["heat"])
    pafkit.write_tsv(out / "spectrum.tsv", ["kind", "carriers", "alleles"], [{"kind": k, "carriers": c, "alleles": v} for (k, c), v in sorted(res["spectrum"].items())])
    pafkit.write_tsv(out / "groups.tsv", ["level", "group", "status", "kind", "alleles"],
                     [{"level": a, "group": b, "status": s, "kind": k, "alleles": v} for (a, b, s, k), v in sorted(res["groups"].items())])
    pafkit.write_tsv(out / "windows.tsv", ["chrom", "window_mb", "kind", "sites"],
                     [{"chrom": c, "window_mb": w, "kind": k, "sites": v} for (c, w, k), v in sorted(res["windows"].items())])
    with gzip.open(out / "sv_presence.tsv.gz", "wt") as fh:
        fh.write("#genomes\t" + ",".join(names) + "\nchrom\tpos\tallele\tclass\tlength_diff\tcarriers_mask\tmissing_mask\n")
        for r in presence:
            fh.write("\t".join(map(str, r)) + "\n")
    ref_bp = comp[0]["bp"] if comp else 0
    lines = ["# Pangenome landscape tables", "",
             "- SV graph ({}): {:,} bp; reference {}: {:,} bp ({:.2f}%); extra {:,} bp = {:.2f}% relative to the reference".format(
                 svgfa.name, total, comp[0]["genome"], ref_bp, 100 * ref_bp / total, total - ref_bp, 100 * (total - ref_bp) / ref_bp),
             "- sites: {:,} top-level records counted; {} of 1 Mb or more left out".format(res["sites"], res["large"]),
             "- SV alleles: {}".format(", ".join("{} {:,}".format(c, res["types"][c]) for c in SV)),
             "- genome-wide genomes: {} (excluded: {})".format(len(names), ", ".join(sorted(exclude)) or "none"),
             "- heatmap: {} SV sites (seed {})".format(len(res["heat"]), args.seed)]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[2:]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
