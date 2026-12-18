"""Executed shell tests for nanopore Kraken2, ARTIC minion and helpers."""

import gzip
import json
import os

from rule_test_base import RuleShellTestBase, PY


KRAKEN2_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(args) + "\n")
if os.environ.get("STUB_KRAKEN2_FAIL") == "1":
    sys.exit(1)
if os.environ.get("STUB_KRAKEN2_NO_OUTPUT") == "1":
    # still write the report, but no unclassified FASTQ
    report = args[args.index("--report") + 1]
    open(report, "w").write("report\n")
    sys.exit(0)
report = args[args.index("--report") + 1]
unclass = args[args.index("--unclassified-out") + 1]
open(report, "w").write("  200 sequences unclassified (100%)\n")
if os.environ.get("STUB_KRAKEN2_SUFFIX") == "1":
    unclass = unclass[:-len(".fastq")] + "_0.fastq"
if os.environ.get("STUB_KRAKEN2_EMPTY") == "1":
    open(unclass, "w").write("")
    sys.exit(0)
if os.environ.get("STUB_KRAKEN2_BAD_LINES") == "1":
    open(unclass, "w").write("@r1\nACGT\n+\n")
    sys.exit(0)
open(unclass, "w").write("@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n")
"""

PIGZ_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
if "-t" in args:
    path = args[-1]
    try:
        with gzip.open(path, "rb") as fh:
            fh.read()
    except Exception:
        sys.exit(1)
    sys.exit(0)
if "-f" in args and "-c" not in args:
    paths = [a for a in args if not a.startswith("-") and not a.isdigit()]
    path = paths[-1]
    with open(path, "rb") as fh:
        data = fh.read()
    with gzip.open(path + ".gz", "wb") as fh:
        fh.write(data)
    os.remove(path)
    sys.exit(0)
if "-c" in args:
    paths = [a for a in args if not a.startswith("-") and a.isdigit() is False]
    path = paths[-1]
    with open(path, "rb") as fh:
        data = fh.read()
    sys.stdout.buffer.write(gzip.compress(data))
    sys.exit(0)
sys.exit(2)
"""

ARTIC_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_ARTIC_FAIL") == "1":
    sys.exit(1)
sub = args[0]
if sub == "guppyplex":
    out = args[args.index("--output") + 1]
    with open(out, "w") as fh:
        fh.write("@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n")
    sys.exit(0)
if sub != "minion":
    sys.exit(2)
sample = args[-1]
files = {
    f"{sample}.sorted.bam": "SORTED_BAM",
    f"{sample}.sorted.bam.bai": "BAI",
    f"{sample}.primertrimmed.rg.sorted.bam": "TRIM_BAM",
    f"{sample}.primertrimmed.rg.sorted.bam.bai": "TRIM_BAI",
    f"{sample}.pass.vcf.gz": "PASS_VCF",
    f"{sample}.pass.vcf.gz.tbi": "TBI",
    f"{sample}.consensus.fasta": ">custom_contig\nACGTACGTAC\n",
}
for name, content in files.items():
    with open(name, "w") as fh:
        fh.write(content)
"""


class Kraken2NanoporeTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("kraken2", KRAKEN2_STUB)
        self.py_stub("pigz", PIGZ_STUB)
        self.write_gz("fastq/S1.fastq.gz", "@r1\nACGT\n+\nIIII\n")
        self.write("reference/kraken2_db/k2d", "DB")
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        self.args_log = self.wd.root / "k2_args.log"
        return {
            "TMPDIR": str(self.tmpdir),
            "STUB_ARGS_LOG": str(self.args_log),
        }

    def test_success_writes_gzipped_fastq_and_validates(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("kraken2_nanopore", env_extra=env)
        expected = "@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n"
        with gzip.open(self.wd.root / outputs[0], "rt") as fh:
            self.assertEqual(fh.read(), expected)
        self.assertIn("unclassified", self.wd.read(outputs[1]))
        args = json.loads(self.args_log.read_text().splitlines()[0])
        self.assertIn("--output", args)
        self.assertEqual(args[args.index("--output") + 1], "/dev/null")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_suffixed_output_is_normalised(self):
        env = self._setup()
        env["STUB_KRAKEN2_SUFFIX"] = "1"
        proc, _, outputs = self.assert_run_ok("kraken2_nanopore", env_extra=env)
        with gzip.open(self.wd.root / outputs[0], "rt") as fh:
            self.assertIn("@r1", fh.read())

    def test_failure_and_missing_or_empty_outputs_fail_closed(self):
        for mode in ("FAIL", "NO_OUTPUT", "EMPTY", "BAD_LINES"):
            env = self._setup()
            self.write("kraken2/S1.unclassified.fastq.gz", "STALE")
            self.write("kraken2/S1.report.txt", "STALE")
            if mode == "FAIL":
                env["STUB_KRAKEN2_FAIL"] = "1"
            elif mode == "NO_OUTPUT":
                env["STUB_KRAKEN2_NO_OUTPUT"] = "1"
            elif mode == "EMPTY":
                env["STUB_KRAKEN2_EMPTY"] = "1"
            else:
                env["STUB_KRAKEN2_BAD_LINES"] = "1"
            self.assert_run_fails("kraken2_nanopore", env_extra=env)
            self.assert_no_path("kraken2/S1.unclassified.fastq.gz")
            self.assert_no_path("kraken2/S1.report.txt")
            self.assertEqual(list(self.tmpdir.iterdir()), [])


class ArticGuppyplexTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("artic", ARTIC_STUB)
        self.py_stub("pigz", PIGZ_STUB)
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        self.args_log = self.wd.root / "guppyplex_args.log"
        return {
            "TMPDIR": str(self.tmpdir),
            "STUB_ARGS_LOG": str(self.args_log),
        }

    def test_success_passes_barcode_directory_and_writes_gzip(self):
        env = self._setup()
        barcode_dir = "test/fixtures/raw_nanopore/barcode1"
        proc, _, outputs = self.assert_run_ok(
            "artic_guppyplex",
            input_override={0: [barcode_dir]},
            env_extra=env,
        )
        with gzip.open(self.wd.root / outputs[0], "rt") as fh:
            content = fh.read()
        self.assertIn("@r1", content)
        call = json.loads(self.args_log.read_text().splitlines()[0])
        args = call["args"]
        self.assertEqual(args[0], "guppyplex")
        # the pattern input is the barcode directory itself (old dirname bug
        # scanned its parent and produced no FASTQ)
        self.assertEqual(args[args.index("--directory") + 1], barcode_dir)
        self.assertNotEqual(args[args.index("--directory") + 1], "test/fixtures/raw_nanopore")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_primer_set_version_1200_window(self):
        env = self._setup()
        self.assert_run_ok(
            "artic_guppyplex",
            input_override={0: ["test/fixtures/raw_nanopore/barcode1"]},
            config={"primer_set_version": 1200},
            env_extra=env,
        )
        args = json.loads(self.args_log.read_text().splitlines()[0])["args"]
        self.assertEqual(args[args.index("--min-length") + 1], "250")
        self.assertEqual(args[args.index("--max-length") + 1], "1500")

    def test_failure_clears_stale_output(self):
        env = self._setup()
        env["STUB_ARTIC_FAIL"] = "1"
        self.write("fastq/S1.fastq.gz", "STALE")
        self.assert_run_fails(
            "artic_guppyplex",
            input_override={0: ["test/fixtures/raw_nanopore/barcode1"]},
            env_extra=env,
        )
        self.assert_no_path("fastq/S1.fastq.gz")
        self.assertEqual(list(self.tmpdir.iterdir()), [])


class ArticMinionTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("artic", ARTIC_STUB)
        self.write_gz("fastq/S1.variants.fastq.gz", "@r1\nACGT\n+\nIIII\n")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.write(
            "reference/primers.bed",
            "custom_contig\t0\t10\tP1_LEFT\t0\t+\n"
            "custom_contig\t20\t30\tP1_RIGHT\t0\t-\n",
        )
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        self.args_log = self.wd.root / "artic_args.log"
        return {
            "TMPDIR": str(self.tmpdir),
            "STUB_ARGS_LOG": str(self.args_log),
        }

    def test_success_uses_routed_reads_raw_primers_and_scratch(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("artic_minion", env_extra=env)
        self.assertEqual(self.wd.read(outputs[0]), "SORTED_BAM")
        self.assertEqual(self.wd.read(outputs[2]), "TRIM_BAM")
        self.assertEqual(self.wd.read(outputs[6]), ">custom_contig\nACGTACGTAC\n")
        call = json.loads(self.args_log.read_text().splitlines()[0])
        args = call["args"]
        self.assertEqual(args[0], "minion")
        self.assertEqual(
            os.path.realpath(args[args.index("--read-file") + 1]),
            os.path.realpath(self.wd.root / "fastq/S1.variants.fastq.gz"),
        )
        self.assertEqual(
            os.path.realpath(args[args.index("--bed") + 1]),
            os.path.realpath(self.wd.root / "reference/primers.bed"),
        )
        self.assertTrue(args[args.index("--model-dir") + 1].endswith("models"))
        self.assertNotEqual(os.path.realpath(call["cwd"]), os.path.realpath(self.wd.root))
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_explicit_model_config_branch(self):
        env = self._setup()
        self.assert_run_ok(
            "artic_minion",
            config={
                "artic_minion_model_dir": "/opt/models",
                "artic_minion_model": "r941_min_high_g360",
            },
            env_extra=env,
        )
        args = json.loads(self.args_log.read_text().splitlines()[0])["args"]
        self.assertEqual(args[args.index("--model-dir") + 1], "/opt/models")
        self.assertEqual(args[args.index("--model") + 1], "r941_min_high_g360")

    def test_failure_clears_stale_outputs(self):
        env = self._setup()
        env["STUB_ARTIC_FAIL"] = "1"
        self.write("variants/artic_minion/S1.sorted.bam", "STALE")
        self.write("variants/ivar/consensus/bcftools/S1.consensus.fa", "STALE")
        self.assert_run_fails("artic_minion", env_extra=env)
        self.assert_no_path("variants/artic_minion/S1.sorted.bam")
        self.assert_no_path("variants/ivar/consensus/bcftools/S1.consensus.fa")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_missing_consensus_header_fails(self):
        env = self._setup()
        self.py_stub(
            "artic",
            ARTIC_STUB.replace('">custom_contig\\nACGTACGTAC\\n"', '"ACGTACGTAC\\n"'),
        )
        self.assert_run_fails("artic_minion", env_extra=env)
        self.assert_no_path("variants/artic_minion/S1.sorted.bam")


class CollapsePrimersTests(RuleShellTestBase):
    def test_collapse_and_failure(self):
        self.py_stub  # real python3/bundled script runs via the python wrapper
        proc, _, outputs = self.assert_run_ok("collapse_primers")
        self.assertTrue(self.wd.exists(outputs[0]))
        self.assertIn("ARTIC_V1", self.wd.read(outputs[0]))
        self.write("reference/primers.bed", "bad\n")
        self.write(outputs[0], "STALE")
        self.assert_run_fails("collapse_primers")
        self.assert_no_path(outputs[0])


if __name__ == "__main__":
    import unittest
    unittest.main()
