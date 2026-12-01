#!/usr/bin/env python3
"""Write the bubbles of a finished graph run as a VCF relative to the reference (vg deconstruct, in the Cactus image).

Reads graph/<version>/<run>/out/<run>.full.gbz and <run>.full.snarls and writes graph/<version>/<run>/variants/:
  <run>.full.vcf.gz (BGZF) and its .tbi index; deconstruct.json (command, vg version, inputs and outputs with sha256,
  start and end, wall and CPU time, peak memory, record counts); deconstruct.log.

Inside the image (spec v0.18, section 6):
  vg deconstruct -P <reference> -C -a -r <run>.full.snarls -t <threads> <run>.full.gbz | bgzip -@ <threads>
  then tabix -p vcf.
-P names the reference sample (from the run's own --reference); -C writes contig names alone (NC_...), as the RefSeq
annotation names them; -a reports nested bubbles too, with LV (level) and PS (parent) tags, so an insertion inside a
larger bubble is kept; -r reuses the snarls the run wrote. taskset confines it to --cpus.

Dry run by default; --go runs it, after checking that vg, bgzip and tabix are in the image. Nothing is overwritten: an
existing output folder stops the run, and the VCF is written as .partial and renamed when complete.
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

DEFAULT_SIF = Path.home() / "containers" / "cactus_v4.0.0.sif"
DEFAULT_SCRATCH = Path.home() / "scratch" / "ga-alignment"


def sha256_file(path, chunk=1 << 20):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def option_value(command, name, default):
    return command[command.index(name) + 1] if name in command and command.index(name) + 1 < len(command) else default


def vcf_counts(path):
    """Records, by nesting level (LV), and by size class: SNV, indel (< 50 bp), structural (>= 50 bp)."""
    total, levels, sizes = 0, Counter(), Counter()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            total += 1
            f = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, "") for kv in f[7].split(";"))
            levels[info.get("LV", "0")] += 1
            alts = [a for a in f[4].split(",") if a not in (".", "*")]
            diff = max([abs(len(a) - len(f[3])) for a in alts] or [0])
            longest = max([len(a) for a in alts] + [len(f[3])])
            sizes["snv" if longest == 1 else "sv_50" if diff >= 50 else "indel_or_mnp"] += 1
    return {"records": total, "by_level": dict(sorted(levels.items())), "by_size": dict(sorted(sizes.items()))}


def parse_args(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="all", help="the graph run folder (default: %(default)s)")
    p.add_argument("--version", default="GR_v1")
    p.add_argument("--out-name", default="variants", help="output folder inside the run folder (default: %(default)s)")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--cpus", help="the CPU list for taskset (default: the first --threads CPUs)")
    p.add_argument("--sif", type=Path, default=DEFAULT_SIF)
    p.add_argument("--scratch", type=Path, default=DEFAULT_SCRATCH)
    p.add_argument("--taskset", default="taskset")
    p.add_argument("--apptainer", default="apptainer")
    p.add_argument("--go", action="store_true", help="run it")
    args = p.parse_args(argv)
    args.cpus = args.cpus or "0-{}".format(args.threads - 1)
    return args


def main(argv=None):
    args = parse_args(argv)
    folder = Path(args.scratch).expanduser() / "graph" / args.version / args.run
    gbz, snarls = folder / "out" / "{}.full.gbz".format(args.run), folder / "out" / "{}.full.snarls".format(args.run)
    record_path = folder / "run.json"
    if not record_path.exists() or json.loads(record_path.read_text())[-1].get("exit_status") != 0:
        raise SystemExit("{}: no finished graph run (run.json with exit 0)".format(folder))
    for f in (gbz, snarls):
        if not f.exists():
            raise SystemExit("{} is missing; the run must have written the GBZ and its snarls (--gbz)".format(f))
    reference = option_value(json.loads(record_path.read_text())[-1].get("command", []), "--reference", "MZ_NMK2024a")
    dest = folder / args.out_name
    vcf = dest / "{}.full.vcf.gz".format(args.run)
    inner = ("set -o pipefail; vg deconstruct -P {ref} -C -a -r {sn} -t {t} {gbz} | bgzip -@ {t} > {vcf}.partial && "
             "mv {vcf}.partial {vcf} && tabix -p vcf {vcf}").format(ref=reference, sn=snarls, t=args.threads, gbz=gbz, vcf=vcf)
    base = [args.apptainer, "exec", "--cleanenv", "--bind", "{0}:{0}".format(folder), str(args.sif)]
    cmd = [args.taskset, "-c", args.cpus] + base + ["bash", "-c", inner]
    print("deconstruct_graph.py: {} -> {}".format(gbz, dest))
    print("  " + " ".join(cmd[:-1]) + " '" + inner + "'")
    if not args.go:
        print("Dry run: nothing has been written or run. Add --go to run it.")
        return 0
    if dest.exists():
        raise SystemExit("{} exists; a new deconstruction needs a new --out-name (nothing is overwritten)".format(dest))
    check = subprocess.run(base + ["bash", "-c", "command -v vg bgzip tabix && vg version | head -1"], capture_output=True, text=True)
    found = check.stdout.strip().splitlines()
    if check.returncode != 0 or len(found) < 4:
        raise SystemExit("the image lacks one of vg, bgzip, tabix:\n" + check.stdout + check.stderr)
    dest.mkdir(parents=True)
    record = {"run": args.run, "reference": reference, "vg_version": found[-1], "tools": found[:3], "command": cmd,
              "sif": str(args.sif), "inputs": [{"file": str(f), "sha256": sha256_file(f)} for f in (gbz, snarls)]}
    start, clock = datetime.datetime.now(datetime.timezone.utc), time.monotonic()
    with open(dest / "deconstruct.log", "ab") as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        _, status, usage = os.wait4(proc.pid, 0)
    code = os.waitstatus_to_exitcode(status) if hasattr(os, "waitstatus_to_exitcode") else os.WEXITSTATUS(status)
    record.update(start_utc=start.strftime("%Y-%m-%dT%H:%M:%SZ"),
                  end_utc=datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                  wall_s=round(time.monotonic() - clock, 1), cpu_s=round(usage.ru_utime + usage.ru_stime, 1),
                  largest_process_peak_gb=round(usage.ru_maxrss / 1024 / 1024, 2), exit_status=code)
    if code == 0 and vcf.exists():
        record["outputs"] = [{"file": str(f), "sha256": sha256_file(f)} for f in (vcf, Path(str(vcf) + ".tbi")) if f.exists()]
        record["counts"] = vcf_counts(vcf)
    (dest / "deconstruct.json").write_text(json.dumps(record, indent=2) + "\n")
    counts = record.get("counts", {})
    print("{} {}: exit {}, {:.0f} min wall, largest process {} GB; {} records {} {}. Record: {}".format(
        "done" if code == 0 else "FAILED", args.run, code, record["wall_s"] / 60, record["largest_process_peak_gb"],
        counts.get("records", 0), counts.get("by_level", {}), counts.get("by_size", {}), dest / "deconstruct.json"))
    return 0 if code == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
