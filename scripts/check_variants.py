#!/usr/bin/env python3
"""Check and summarize a graph run's bubble variant file (spec section 5, item 6).

Reads graph/<version>/<run>/variants/<run>.full.vcf.gz and the run's reference FASTA (the first genome in seqfile.txt)
and writes graph/<version>/<run>/variants/checks/<stamp>/: report.md, levels.tsv, kinds.tsv, samples.tsv,
chromosomes.tsv, spectrum.tsv.

Exact (pass or fail): every record's CHROM is a reference contig; its REF equals the reference at POS (upper case); it has
one genotype per sample; the samples are the run's genomes except the reference. RS and RD give the reference span of the
record's top-level site (vg deconstruct): for a top-level record they equal POS and POS + len(REF); a nested record lies
within them, and they equal the span of a top-level record on the same chromosome (rule corrected 2026-12-01: the first
version wrongly expected every record's own span).

Reported: records by nesting level (LV); top-level (LV=0) records by kind: SNV, small (< 50 bp: indels and multi-base
changes), and >= 50 bp as insertion, deletion or complex; per sample at top level: called, non-reference, missing; per
chromosome at top level; and, at biallelic top-level sites, how many genomes carry the non-reference allele. Missing (.)
means the sample's path does not cover the site, not that it carries the reference allele.

Read-only on its inputs. Dry run by default; --go writes the check folder, which is never overwritten.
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
KINDS = ("snv", "small", "insertion_50", "deletion_50", "complex_50")


def kind(ref, alts):
    alts = [a for a in alts if a not in (".", "*")] or [ref]
    if max(len(a) for a in alts + [ref]) == 1:
        return "snv"
    diff = max(abs(len(a) - len(ref)) for a in alts)
    if diff < 50:
        return "small"
    if all(len(a) >= len(ref) for a in alts):
        return "insertion_50"
    if all(len(a) <= len(ref) for a in alts):
        return "deletion_50"
    return "complex_50"


def genotype(field):
    gt = field.split(":", 1)[0].replace("|", "/")
    calls = [g for g in gt.split("/") if g != "."]
    if not calls:
        return "missing"
    return "ref" if all(g == "0" for g in calls) else "alt"


def check(vcf, reference, expected_samples):
    """One pass over the VCF; returns the problems (kind: [count, examples]) and the summaries."""
    problems = collections.defaultdict(lambda: [0, []])
    def problem(what, example, n=1):
        problems[what][0] += n
        if len(problems[what][1]) < 5:
            problems[what][1].append(example)
    levels, kinds = collections.Counter(), collections.Counter()
    per_sample, per_chrom, spectrum = None, collections.defaultdict(collections.Counter), collections.Counter()
    samples = []
    current, top_spans, nested_spans = None, set(), collections.Counter()
    def close_chromosome():
        for (rs, rd), n in nested_spans.items():
            if (rs, rd) not in top_spans:
                problem("nested_parent", "{}:{}-{} ({} nested records; no top-level record spans it)".format(current, rs, rd, n), n)
        top_spans.clear()
        nested_spans.clear()
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = f[9:]
                per_sample = {s: collections.Counter() for s in samples}
                if sorted(samples) != sorted(expected_samples):
                    problem("samples", "VCF {} vs run {}".format(sorted(set(samples) ^ set(expected_samples)), ""))
                continue
            chrom, pos, ref, alts = f[0], int(f[1]), f[3], f[4].split(",")
            info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
            seq = reference.get(chrom)
            if seq is None:
                problem("contig", "{}:{}".format(chrom, pos))
            elif seq[pos - 1:pos - 1 + len(ref)] != ref.upper().encode():
                problem("ref", "{}:{} REF {} reference {}".format(chrom, pos, ref[:20], seq[pos - 1:pos - 1 + min(len(ref), 20)].decode()))
            if chrom != current:
                close_chromosome()
                current = chrom
            level = info.get("LV", "0")
            if "RS" in info:
                rs, rd = int(info["RS"]), int(info.get("RD", pos + len(ref)))
                if level == "0":
                    if rs != pos or rd != pos + len(ref):
                        problem("rs_rd", "{}:{} RS={} RD={} len(REF)={}".format(chrom, pos, rs, rd, len(ref)))
                    top_spans.add((rs, rd))
                else:
                    if not (rs <= pos and pos + len(ref) <= rd):
                        problem("nested_outside", "{}:{} LV={} outside RS={} RD={}".format(chrom, pos, level, rs, rd))
                    nested_spans[(rs, rd)] += 1
            gts = f[9:]
            if len(gts) != len(samples):
                problem("genotypes", "{}:{} {} genotypes for {} samples".format(chrom, pos, len(gts), len(samples)))
                continue
            levels[level] += 1
            if level != "0":
                continue
            k = kind(ref, alts)
            kinds[k] += 1
            per_chrom[chrom]["records"] += 1
            per_chrom[chrom][k] += 1
            carriers = 0
            for s, g in zip(samples, gts):
                state = genotype(g)
                per_sample[s][state] += 1
                carriers += state == "alt"
            if len(alts) == 1:
                spectrum[carriers] += 1
    close_chromosome()
    return problems, {"samples": samples, "levels": levels, "kinds": kinds, "per_sample": per_sample or {},
                      "per_chrom": per_chrom, "spectrum": spectrum}


def write_outputs(outdir, vcf, problems, s):
    outdir.mkdir(parents=True)
    level_rows = [{"level": k, "records": v} for k, v in sorted(s["levels"].items(), key=lambda kv: int(kv[0]))]
    kind_rows = [{"kind": k, "records": s["kinds"].get(k, 0)} for k in KINDS]
    sample_rows = [{"sample": n, "called": c["ref"] + c["alt"], "non_reference": c["alt"], "missing": c["missing"]}
                   for n, c in sorted(s["per_sample"].items())]
    chrom_rows = [dict({"chrom": n, "records": c["records"]}, **{k: c.get(k, 0) for k in KINDS}) for n, c in sorted(s["per_chrom"].items())]
    spectrum_rows = [{"genomes_carrying": k, "sites": v} for k, v in sorted(s["spectrum"].items())]
    pafkit.write_tsv(outdir / "levels.tsv", ["level", "records"], level_rows)
    pafkit.write_tsv(outdir / "kinds.tsv", ["kind", "records"], kind_rows)
    pafkit.write_tsv(outdir / "samples.tsv", ["sample", "called", "non_reference", "missing"], sample_rows)
    pafkit.write_tsv(outdir / "chromosomes.tsv", ["chrom", "records"] + list(KINDS), chrom_rows)
    pafkit.write_tsv(outdir / "spectrum.tsv", ["genomes_carrying", "sites"], spectrum_rows)
    total = sum(s["levels"].values())
    passed = not problems
    lines = ["# Bubble variant file: checks", "", "- file: {}".format(vcf),
             "- exact: {} ({:,} records; problems: {})".format("PASS" if passed else "FAIL", total,
                                                               ", ".join("{} {:,}".format(k, v[0]) for k, v in problems.items()) or "none")]
    for k, (n, examples) in problems.items():
        lines.append("  - {}: {}".format(k, " | ".join(examples)))
    lines += ["", "## Records by nesting level", "", "| level | records |", "|---|---|"]
    lines += ["| {level} | {records:,} |".format(**r) for r in level_rows]
    lines += ["", "## Top-level records by kind", "", "| kind | records |", "|---|---|"]
    lines += ["| {kind} | {records:,} |".format(**r) for r in kind_rows]
    lines += ["", "## Per sample, top level (missing: the sample's path does not cover the site)", "",
              "| sample | called | non-reference | missing |", "|---|---|---|---|"]
    lines += ["| {sample} | {called:,} | {non_reference:,} | {missing:,} |".format(**r) for r in sample_rows]
    lines += ["", "## Genomes carrying the non-reference allele, biallelic top-level sites", "",
              "| genomes | sites |", "|---|---|"] + ["| {genomes_carrying} | {sites:,} |".format(**r) for r in spectrum_rows]
    lines += ["", "Per chromosome: chromosomes.tsv."]
    (outdir / "report.md").write_text("\n".join(lines) + "\n")
    return passed


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true", help="run the check and write its folder")
    args = p.parse_args(argv)
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    vcf = folder / "variants" / "{}.full.vcf.gz".format(args.run)
    seqfile = [line.split("\t") for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    if not vcf.exists():
        raise SystemExit("{} is missing; run deconstruct_graph.py first".format(vcf))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    outdir = folder / "variants" / "checks" / stamp
    print("check_variants.py: {} against {} ({}) -> {}".format(vcf, seqfile[0][1], seqfile[0][0], outdir))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if outdir.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(outdir))
    reference = pafkit.read_fasta(seqfile[0][1])
    problems, summary = check(vcf, reference, [name for name, _ in seqfile[1:]])
    passed = write_outputs(outdir, vcf, problems, summary)
    print("exact: {}; {:,} records; report: {}".format("PASS" if passed else "FAIL", sum(summary["levels"].values()),
                                                        outdir / "report.md"))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
