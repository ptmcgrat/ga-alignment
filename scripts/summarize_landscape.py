#!/usr/bin/env python3
"""Tables for the pangenome landscape figures (spec section 5, item 7): graph composition (after Quah et al. 2025,
Fig. 1C) from the full GFA, and the SV landscape (after their Fig. 3) from the checked bubble variant file.

Reads graph/<version>/<run>/seqfile.txt, out/<run>.full.gfa.gz and variants/<run>.full.vcf.gz; writes
graph/<version>/<run>/landscape/<stamp>/:
  composition.tsv    per genome in construction order (the seqfile's, reference first): path length; new sequence (bp,
                     nodes) crossed by no earlier genome; private sequence (bp, nodes) crossed by no other genome
  frequency.tsv      graph sequence by the number of genome-wide genomes crossing it (bp, nodes)
  growth.tsv         expected graph size for k genome-wide genomes chosen at random (exact expectation)
  sv_types.tsv       non-reference alleles at the retained SV bubbles, by type
  sv_lengths.tsv     those alleles by length difference (log10 bins of 0.1), carrier count and type
  sv_heatmap.tsv     each genome-wide genome's length difference at up to --heatmap random retained bubbles (seeded)
  large_bubbles.tsv  top-level records with REF of 1 Mb or more (inversion bubbles), reported apart
  summary.md         the headline numbers; extra sequence both relative to the reference and as a share of the graph
Genome-wide genomes: the run's genomes except --exclude (YH_LG10Y covers one chromosome). Retained SV bubbles: top-level;
REF < 1 Mb; some allele differs from REF in length by >= 50 bp, or has the same length (>= 50 bp) and another sequence;
called in at least --min-called genome-wide non-reference genomes. Types per non-reference allele (Crysnanto et al.
2021, as Quah et al.): complete insertion (REF is a prefix or suffix of the allele), partial insertion (longer
otherwise), complete deletion (the allele is a prefix or suffix of REF), partial deletion (shorter otherwise),
substitution/inversion (same length). Read-only on its inputs; dry run by default; --go writes the folder.
"""
import argparse
import array
import collections
import datetime
import gzip
import math
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
TYPES = ("complete_deletion", "partial_deletion", "partial_insertion", "complete_insertion", "substitution_inversion")
STEP = re.compile(r"[<>](\d+)")


def allele_type(ref, alt):
    d = len(alt) - len(ref)
    if d > 0:
        return "complete_insertion" if alt.startswith(ref) or alt.endswith(ref) else "partial_insertion"
    if d < 0:
        return "complete_deletion" if ref.startswith(alt) or ref.endswith(alt) else "partial_deletion"
    return "substitution_inversion"


def length_bin(diff):
    return "0" if diff == 0 else "{:.1f}".format(math.floor(math.log10(abs(diff)) * 10) / 10)


def composition(gfa, samples, included):
    """Node lengths, then which genomes cross each node; returns per-genome and frequency tables."""
    lengths = array.array("I")
    with gzip.open(gfa, "rt") as fh:
        for line in fh:
            if line.startswith("S\t"):
                _, nid, seq = line.rstrip("\n").split("\t")[:3]
                i = int(nid)
                if i >= len(lengths):
                    lengths.extend([0] * (i + 1 - len(lengths)))
                lengths[i] = len(seq)
    masks = array.array("I", bytes(4 * len(lengths)))
    index = {s: k for k, s in enumerate(samples)}
    path_bp = collections.Counter()
    with gzip.open(gfa, "rt") as fh:
        for line in fh:
            if not line.startswith("W\t"):
                continue
            f = line.rstrip("\n").split("\t")
            bit = 1 << index[f[1]]
            path_bp[f[1]] += int(f[5]) - int(f[4])
            m = masks
            for x in STEP.finditer(f[6]):
                m[int(x.group(1))] |= bit
    inc_mask = sum(1 << index[s] for s in included)
    new_bp, new_nodes, priv_bp, priv_nodes = (collections.Counter() for _ in range(4))
    freq_bp, freq_nodes = collections.Counter(), collections.Counter()
    total = uncrossed = 0
    for i, n in enumerate(lengths):
        if not n:
            continue
        m = masks[i]
        if not m:
            uncrossed += n
            continue
        total += n
        first = (m & -m).bit_length() - 1
        new_bp[first] += n
        new_nodes[first] += 1
        if m & (m - 1) == 0:
            priv_bp[first] += n
            priv_nodes[first] += 1
        f = bin(m & inc_mask).count("1")
        freq_bp[f] += n
        freq_nodes[f] += 1
    rows = [{"genome": s, "order": k + 1, "path_bp": path_bp[s], "new_bp": new_bp[k], "new_nodes": new_nodes[k],
             "private_bp": priv_bp[k], "private_nodes": priv_nodes[k]} for k, s in enumerate(samples)]
    n_inc = len(included)
    freq = [{"genomes": f, "bp": freq_bp[f], "nodes": freq_nodes[f]} for f in range(0, n_inc + 1) if freq_bp[f] or freq_nodes[f]]
    growth = []
    for k in range(1, n_inc + 1):
        expect = sum(bp * (1 - math.comb(n_inc - f, k) / math.comb(n_inc, k)) for f, bp in freq_bp.items() if f > 0)
        growth.append({"genomes": k, "expected_bp": round(expect)})
    return rows, freq, growth, total, uncrossed


def sv_landscape(vcf, wide, min_called, heatmap_n, seed):
    rng = random.Random(seed)
    types, lengths, large, heat = collections.Counter(), collections.Counter(), [], []
    retained = seen = 0
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                cols = [i for i, s in enumerate(f) if i >= 9 and s in wide]
                names = [f[i] for i in cols]
                continue
            info = f[7]
            if "LV=" in info and "LV=0" not in info.split(";"):
                continue
            ref, alleles = f[3], [f[3]] + f[4].split(",")
            gts = []
            for i in cols:
                g = f[i].split(":", 1)[0].replace("|", "/").split("/")[0]
                gts.append(None if g == "." else int(g))
            called = sum(g is not None for g in gts)
            if len(ref) >= 1_000_000:
                large.append({"chrom": f[0], "pos": f[1], "ref_bp": len(ref), "alleles": len(alleles), "called": called})
                continue
            if called < min_called:
                continue
            if not any(abs(len(a) - len(ref)) >= 50 or (len(a) == len(ref) >= 50 and a != ref) for a in alleles[1:]):
                continue
            retained += 1
            for k in range(1, len(alleles)):
                carriers = sum(g == k for g in gts)
                if not carriers:
                    continue
                t = allele_type(ref, alleles[k])
                types[t] += 1
                lengths[(length_bin(len(alleles[k]) - len(ref)), carriers, t)] += 1
            row = {"chrom": f[0], "pos": f[1]}
            row.update({n: "NA" if g is None else len(alleles[g]) - len(ref) for n, g in zip(names, gts)})
            seen += 1
            if len(heat) < heatmap_n:
                heat.append(row)
            else:
                j = rng.randrange(seen)
                if j < heatmap_n:
                    heat[j] = row
    return retained, types, lengths, large, heat, names


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--exclude", action="append", default=None, help="genomes left out of genome-wide figures (default: YH_LG10Y)")
    p.add_argument("--min-called", type=int, default=20, help="genome-wide non-reference genomes with a called allele (default: 20)")
    p.add_argument("--heatmap", type=int, default=5000)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    samples = [line.split("\t")[0] for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    gfa, vcf = folder / "out" / "{}.full.gfa.gz".format(args.run), folder / "variants" / "{}.full.vcf.gz".format(args.run)
    for f in (gfa, vcf):
        if not f.exists():
            raise SystemExit("{} is missing".format(f))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "landscape" / stamp
    included = [s for s in samples if s not in exclude]
    print("summarize_landscape.py: {} genomes ({} genome-wide; excluded {}) -> {}".format(len(samples), len(included), sorted(exclude), out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    rows, freq, growth, total, uncrossed = composition(gfa, samples, included)
    wide = set(included[1:])
    retained, types, lengths, large, heat, names = sv_landscape(vcf, wide, args.min_called, args.heatmap, args.seed)
    out.mkdir(parents=True)
    pafkit.write_tsv(out / "composition.tsv", ["genome", "order", "path_bp", "new_bp", "new_nodes", "private_bp", "private_nodes"], rows)
    pafkit.write_tsv(out / "frequency.tsv", ["genomes", "bp", "nodes"], freq)
    pafkit.write_tsv(out / "growth.tsv", ["genomes", "expected_bp"], growth)
    pafkit.write_tsv(out / "sv_types.tsv", ["type", "alleles"], [{"type": t, "alleles": types[t]} for t in TYPES])
    pafkit.write_tsv(out / "sv_lengths.tsv", ["log10_length_bin", "carriers", "type", "alleles"],
                     [{"log10_length_bin": b, "carriers": c, "type": t, "alleles": n} for (b, c, t), n in sorted(lengths.items())])
    pafkit.write_tsv(out / "sv_heatmap.tsv", ["chrom", "pos"] + names, heat)
    pafkit.write_tsv(out / "large_bubbles.tsv", ["chrom", "pos", "ref_bp", "alleles", "called"], large)
    ref_bp = rows[0]["new_bp"]
    extra = total - ref_bp
    lines = ["# Pangenome landscape tables", "",
             "- graph: {:,} bp in nodes crossed by some path ({:,} bp crossed by none)".format(total, uncrossed),
             "- reference ({}): {:,} bp; extra sequence: {:,} bp = {:.2f}% relative to the reference, {:.2f}% of the graph".format(
                 samples[0], ref_bp, extra, 100 * extra / ref_bp, 100 * extra / total),
             "- genome-wide genomes: {} (excluded: {})".format(len(included), ", ".join(sorted(exclude)) or "none"),
             "- retained SV bubbles: {:,}; non-reference alleles by type: {}".format(retained, ", ".join("{} {:,}".format(t, types[t]) for t in TYPES)),
             "- large bubbles (REF >= 1 Mb), reported apart: {}".format(len(large)),
             "- heatmap: {} bubbles (seed {})".format(len(heat), args.seed)]
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[2:]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
