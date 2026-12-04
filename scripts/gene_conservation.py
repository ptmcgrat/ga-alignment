#!/usr/bin/env python3
"""Fig. 6B-C, after Quah et al. 2025: how much of each gene every genome's path covers in the graph, with `odgi pav`
(spec section 5, item 9; zip 026).

For every chromosome graph in out/<run>.chroms/*.og: the reference's path names (`odgi paths -L`), a BED of each
protein-coding gene's body and of its exons (merged over its protein-coding mRNAs) on those paths, then
`odgi pav -i <og> -b <bed> -S -M` (ratios grouped by sample, as a matrix). A gene's exon ratio is the length-weighted
mean over its exons. "Conserved" means a ratio above --threshold (Quah et al.: above 95%). Also counts Quah et al.'s
set of genes with no SV unit in the gene body or within 2 kb (from the newest landscape tables' sites.tsv.gz).

Writes graph/<version>/<run>/conservation/<stamp>/: bed/ and pav/ (odgi's raw output and logs), gene_conservation.tsv.gz,
per_genome.tsv (Fig. 6B), spectrum.tsv (Fig. 6C: genes by the number of genome-wide genomes conserving them; all
genomes, not yet by family), sv_free_genes.tsv, summary.md, and the two figures. Dry run by default; --go runs it.
"""
import argparse
import collections
import datetime
import gzip
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pafkit  # noqa: E402

DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"
DEFAULT_SIF = Path.home() / "containers" / "cactus_v4.0.0.sif"


def genes_from_gff(gff):
    """{gene id: (name, chrom, start, end, [merged exons])} for protein-coding genes, 0-based half-open."""
    genes, mrna_gene, exons = {}, {}, collections.defaultdict(list)
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if f[2] == "gene" and attrs.get("gene_biotype") == "protein_coding":
                genes[attrs["ID"]] = (attrs.get("Name", attrs["ID"]), f[0], int(f[3]) - 1, int(f[4]))
            elif f[2] == "mRNA":
                mrna_gene[attrs.get("ID")] = attrs.get("Parent")
            elif f[2] == "exon" and "Parent" in attrs:
                exons[attrs["Parent"]].append((int(f[3]) - 1, int(f[4])))
    per_gene = collections.defaultdict(list)
    for mid, ivs in exons.items():
        if mrna_gene.get(mid) in genes:
            per_gene[mrna_gene[mid]].extend(ivs)
    out = {}
    for gid, (name, chrom, s, e) in genes.items():
        merged = []
        for a, b in sorted(per_gene.get(gid, [])):
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out[gid] = (name, chrom, s, e, [tuple(x) for x in merged])
    return out


def parse_pav(path):
    """Rows of odgi pav -M: [(name, start, end, {sample: ratio})] and the sample names, from its header."""
    rows, samples = [], None
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[:4] == ["chrom", "start", "end", "name"]:
                samples = f[4:]
                continue
            if samples is None or len(f) != 4 + len(samples):
                continue
            rows.append((f[3], int(f[1]), int(f[2]), {s: float(v) for s, v in zip(samples, f[4:])}))
    if samples is None:
        raise SystemExit("{}: no odgi pav matrix header".format(path))
    return rows, samples


def sv_free(genes, sites_path, flank=2000):
    svs = collections.defaultdict(list)
    with gzip.open(sites_path, "rt") as fh:
        for line in fh:
            if line[0] == "#" or line.startswith("chrom\t"):
                continue
            c, s, e, kinds = line.rstrip("\n").split("\t")
            if "sv" in kinds.split(","):
                svs[c].append((int(s), int(e)))
    import bisect
    starts = {c: sorted(v) for c, v in svs.items()}
    free = []
    for gid, (name, chrom, s, e, _) in genes.items():
        ivs = starts.get(chrom, [])
        lo, hi = s - flank, e + flank
        i = bisect.bisect_left(ivs, (lo - 1_000_000, 0))        # SV units are under 1 Mb
        if not any(a < hi and b > lo for a, b in ivs[i:bisect.bisect_left(ivs, (hi, 0))]):
            free.append(gid)
    return free


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--annotation", type=Path)
    p.add_argument("--sif", type=Path, default=DEFAULT_SIF)
    p.add_argument("--apptainer", default="apptainer")
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--threshold", type=float, default=0.95)
    p.add_argument("--exclude", action="append", default=None, help="not genome-wide (default: YH_LG10Y)")
    p.add_argument("--stamp", help=argparse.SUPPRESS)
    p.add_argument("--go", action="store_true")
    args = p.parse_args(argv)
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    seq = [line.split("\t") for line in (folder / "seqfile.txt").read_text().splitlines() if line.strip()]
    reference = seq[0][0]
    annotation = args.annotation or Path(seq[0][1]).parent / "annotation.gff3.gz"
    exclude = set(args.exclude if args.exclude is not None else ["YH_LG10Y"])
    ogs = sorted((folder / "out" / "{}.chroms".format(args.run)).glob("*.og"))
    found = sorted((folder / "landscape").glob("*/sites.tsv.gz"))
    if not annotation.exists() or not ogs:
        raise SystemExit("missing input: annotation {} ({}); chromosome graphs: {}".format(annotation, annotation.exists(), len(ogs)))
    stamp = args.stamp or datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d-%H%M%S")
    out = folder / "conservation" / stamp
    print("gene_conservation.py: {} chromosome graphs; {}; SV units from {} -> {}".format(
        len(ogs), annotation, found[-1] if found else "(no sites.tsv.gz: the SV-free set is skipped)", out))
    if not args.go:
        print("Dry run: nothing has been read or written. Add --go to run it.")
        return 0
    if out.exists():
        raise SystemExit("{} exists (nothing is overwritten)".format(out))
    genes = genes_from_gff(annotation)
    (out / "bed").mkdir(parents=True)
    (out / "pav").mkdir()
    base = [args.apptainer, "exec", "--cleanenv", "--bind", "{0}:{0}".format(folder), str(args.sif)]
    body, enum, eden, samples, located = {}, collections.defaultdict(lambda: collections.defaultdict(float)), collections.defaultdict(float), None, {}
    for og in ogs:
        listed = subprocess.run(base + ["odgi", "paths", "-i", str(og), "-L"], capture_output=True, text=True)
        if listed.returncode != 0:
            raise SystemExit("odgi paths failed on {}: {}".format(og, listed.stderr.strip()[-300:]))
        refpaths = {}
        for name in listed.stdout.split():
            parts = name.split("#")
            if parts[0] == reference and len(parts) >= 3:
                refpaths.setdefault(parts[2], name)
        rows = []
        for gid, (name, chrom, s, e, exons) in sorted(genes.items(), key=lambda x: (x[1][1], x[1][2])):
            if chrom not in refpaths:
                continue
            located[gid] = og.name
            rows.append("{}\t{}\t{}\t{}|body".format(refpaths[chrom], s, e, gid))
            rows += ["{}\t{}\t{}\t{}|exon".format(refpaths[chrom], a, b, gid) for a, b in exons]
        if not rows:
            continue
        bed = out / "bed" / (og.stem + ".bed")
        bed.write_text("\n".join(rows) + "\n")
        raw = out / "pav" / (og.stem + ".tsv")
        with open(raw, "w") as fh, open(out / "pav" / (og.stem + ".log"), "w") as log:
            proc = subprocess.run(base + ["odgi", "pav", "-i", str(og), "-b", str(bed), "-S", "-M", "-t", str(args.threads)], stdout=fh, stderr=log)
        if proc.returncode != 0:
            raise SystemExit("odgi pav failed on {} (see {})".format(og, out / "pav" / (og.stem + ".log")))
        parsed, cols = parse_pav(raw)
        samples = (samples or []) + [c for c in cols if c not in (samples or [])]   # a graph lists only its own samples
        for name, s, e, vals in parsed:
            gid, part = name.rsplit("|", 1)
            if part == "body":
                body[gid] = vals
            else:
                eden[gid] += e - s
                for smp, v in vals.items():
                    enum[gid][smp] += (e - s) * v
    exon = {g: {smp: enum[g][smp] / eden[g] for smp in enum[g]} for g in eden if eden[g] > 0}
    samples = samples or []
    wide = [smp for smp in samples if smp != reference and smp not in exclude]
    with gzip.open(out / "gene_conservation.tsv.gz", "wt") as fh:
        fh.write("\t".join(["gene", "name", "chrom", "start", "end", "part"] + samples) + "\n")
        for gid in sorted(body):
            name, chrom, s, e, _ = genes[gid]
            for part, table in (("body", body), ("exon", exon)):
                if gid in table:
                    fh.write("\t".join([gid, name, chrom, str(s), str(e), part] + ["{:.5f}".format(table[gid].get(smp, 0)) for smp in samples]) + "\n")
    over = lambda table, smp: sum(1 for g in table if table[g].get(smp, 0) > args.threshold)
    per = [{"genome": smp, "genes": len(body), "body_conserved": over(body, smp), "body_percent": "{:.2f}".format(100 * over(body, smp) / max(len(body), 1)),
            "genes_with_exons": len(exon), "exon_conserved": over(exon, smp), "exon_percent": "{:.2f}".format(100 * over(exon, smp) / max(len(exon), 1))}
           for smp in samples]
    pafkit.write_tsv(out / "per_genome.tsv", list(per[0]), per)
    spec_b = collections.Counter(sum(body[g].get(smp, 0) > args.threshold for smp in wide) for g in body)
    spec_e = collections.Counter(sum(exon[g].get(smp, 0) > args.threshold for smp in wide) for g in exon)
    pafkit.write_tsv(out / "spectrum.tsv", ["genomes_conserving", "genes_body", "genes_exon"],
                     [{"genomes_conserving": k, "genes_body": spec_b.get(k, 0), "genes_exon": spec_e.get(k, 0)} for k in range(len(wide) + 1)])
    free = sv_free({g: genes[g] for g in located}, found[-1]) if found else None
    if free is not None:
        pafkit.write_tsv(out / "sv_free_genes.tsv", ["gene", "name"], [{"gene": g, "name": genes[g][0]} for g in sorted(free)])
    rng = lambda key: [float(r[key]) for r in per if r["genome"] in wide]
    lines = ["# Fig. 6B-C tables", "", "- chromosome graphs: {}; protein-coding genes placed on reference paths: {:,} of {:,}".format(len(ogs), len(located), len(genes)),
             "- genome-wide genomes: {} (excluded: {}; the reference is 100% by construction)".format(len(wide), ", ".join(sorted(exclude)) or "none"),
             "- genes conserved above {:.0%} per genome: gene body {:.1f}-{:.1f}%, exons {:.1f}-{:.1f}% (Quah et al.: 83.2-85.6% and 93.5-94.7%)".format(
                 args.threshold, min(rng("body_percent") or [0]), max(rng("body_percent") or [0]), min(rng("exon_percent") or [0]), max(rng("exon_percent") or [0])),
             "- genes conserved in every genome-wide genome: body {:,}, exons {:,}".format(spec_b.get(len(wide), 0), spec_e.get(len(wide), 0))]
    if free is not None:
        lines.append("- genes with no SV unit in the body or within 2 kb: {:,} of {:,} ({:.1f}%; Quah et al.: 17.7%)".format(len(free), len(located), 100 * len(free) / max(len(located), 1)))
    lines.append("- Fig. 6C counts every genome-wide genome; counting by family unit waits for the families to be settled")
    (out / "summary.md").write_text("\n".join(lines) + "\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        rows = [r for r in per if r["genome"] in wide]
        fig, ax = plt.subplots(figsize=(9, 0.28 * len(rows) + 1.2))
        ys = range(len(rows))
        ax.barh([y + 0.2 for y in ys], [float(r["body_percent"]) for r in rows], 0.4, color="#4393c3", label="gene body")
        ax.barh([y - 0.2 for y in ys], [float(r["exon_percent"]) for r in rows], 0.4, color="#1b7837", label="exons")
        ax.set_yticks(list(ys), [r["genome"] for r in rows], fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel("genes conserved above {:.0%} (%)".format(args.threshold))
        ax.set_xlim(left=max(0, min(rng("body_percent") + rng("exon_percent") or [0]) - 10))
        ax.legend(fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        for ext in ("png", "pdf"):
            fig.savefig(out / "fig6b_gene_conservation.{}".format(ext), dpi=300, bbox_inches="tight")
        fig, ax = plt.subplots(figsize=(8, 4))
        ks = list(range(len(wide) + 1))
        ax.bar([k - 0.2 for k in ks], [spec_b.get(k, 0) for k in ks], 0.4, color="#4393c3", label="gene body")
        ax.bar([k + 0.2 for k in ks], [spec_e.get(k, 0) for k in ks], 0.4, color="#1b7837", label="exons")
        ax.set_xlabel("genome-wide genomes conserving the gene (above {:.0%})".format(args.threshold))
        ax.set_ylabel("genes")
        ax.set_yscale("log")
        ax.legend(fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
        for ext in ("png", "pdf"):
            fig.savefig(out / "fig6c_conservation_spectrum.{}".format(ext), dpi=300, bbox_inches="tight")
    except ImportError:
        pass
    print((out / "summary.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
