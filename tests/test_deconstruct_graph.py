"""Tests for scripts/deconstruct_graph.py, with stand-in taskset, apptainer, vg, bgzip and tabix."""
import contextlib
import gzip
import io
import json
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import deconstruct_graph as dg  # noqa: E402

TOOLS = {
    "taskset": '#!/bin/bash\nshift 2\nexec "$@"\n',
    "apptainer": '#!/bin/bash\nwhile [ $# -gt 0 ] && [ "$1" != "bash" ]; do shift; done\nexport PATH="$FAKEBIN:$PATH"\nexec "$@"\n',
    "vg": ('#!/bin/bash\nif [ "$1" = version ]; then echo "vg version v1.78.0-test"; exit 0; fi\n'
           'printf "##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tA\\n"\n'
           'printf "NC_1\\t10\\t>1>3\\tA\\tG\\t60\\t.\\tLV=0\\tGT\\t1\\n"\n'
           'printf "NC_1\\t20\\t>3>9\\tA\\tA%060d\\t60\\t.\\tLV=0\\tGT\\t1\\n" 0\n'
           'printf "NC_1\\t25\\t>4>6\\tAC\\tA\\t60\\t.\\tLV=1;PS=>3>9\\tGT\\t1\\n"\n'),
    "bgzip": '#!/bin/bash\ngzip -c\n',
    "tabix": '#!/bin/bash\ntouch "${@: -1}.tbi"\n',
}


class DeconstructTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.bin = root / "bin"
        self.bin.mkdir()
        for name, text in TOOLS.items():
            p = self.bin / name
            p.write_text(text)
            p.chmod(p.stat().st_mode | stat.S_IEXEC)
        os.environ["FAKEBIN"] = str(self.bin)
        self.scratch = root / "scratch"
        self.run = self.scratch / "graph" / "GR_v1" / "all"
        (self.run / "out").mkdir(parents=True)
        (self.run / "out" / "all.full.gbz").write_bytes(b"gbz")
        (self.run / "out" / "all.full.snarls").write_bytes(b"snarls")
        (self.run / "run.json").write_text(json.dumps([{"exit_status": 0, "command": ["cactus-pangenome", "--reference", "MZ_NMK2024a"]}]))

    def tearDown(self):
        self.tmp.cleanup()

    def main(self, *extra):
        out = io.StringIO()
        argv = ["--scratch", str(self.scratch), "--threads", "4", "--taskset", str(self.bin / "taskset"),
                "--apptainer", str(self.bin / "apptainer")] + list(extra)
        with contextlib.redirect_stdout(out):
            code = dg.main(argv)
        return code, out.getvalue()

    def test_dry_run_shows_the_command_and_writes_nothing(self):
        code, out = self.main()
        self.assertEqual(code, 0)
        self.assertIn("vg deconstruct -P MZ_NMK2024a -C -a -r {} -t 4 {}".format(self.run / "out" / "all.full.snarls",
                                                                                 self.run / "out" / "all.full.gbz"), out)
        self.assertIn("taskset -c 0-3", out)
        self.assertFalse((self.run / "variants").exists())

    def test_a_run_writes_the_vcf_its_index_and_a_record(self):
        code, out = self.main("--go")
        self.assertEqual(code, 0, out)
        dest = self.run / "variants"
        self.assertTrue((dest / "all.full.vcf.gz").exists() and (dest / "all.full.vcf.gz.tbi").exists())
        self.assertFalse((dest / "all.full.vcf.gz.partial").exists())
        record = json.loads((dest / "deconstruct.json").read_text())
        self.assertEqual((record["exit_status"], record["vg_version"]), (0, "vg version v1.78.0-test"))
        self.assertEqual(record["counts"], {"records": 3, "by_level": {"0": 2, "1": 1},
                                            "by_size": {"indel_or_mnp": 1, "snv": 1, "sv_50": 1}})
        self.assertEqual(len(record["inputs"]), 2)

    def test_nothing_is_overwritten(self):
        self.assertEqual(self.main("--go")[0], 0)
        with self.assertRaises(SystemExit):
            self.main("--go")

    def test_an_unfinished_run_stops(self):
        (self.run / "out" / "all.full.gbz").unlink()
        with self.assertRaises(SystemExit):
            self.main()


if __name__ == "__main__":
    unittest.main()
