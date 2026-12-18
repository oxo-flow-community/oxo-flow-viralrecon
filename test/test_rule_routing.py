"""Executed shell tests for read routing, alignment, primer prep and cutadapt."""

import gzip
import json
import os

from rule_test_base import RuleShellTestBase


def read_gz(path):
    with gzip.open(path, "rt") as fh:
        return fh.read()


BOWTIE2_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bowtie2", *args]) + "\n")
print("100 reads; of these:", file=sys.stderr)
if os.environ.get("STUB_BOWTIE2_FAIL") == "1":
    sys.exit(1)
print("@r1\nACGT\n+\nIIII")
"""

SAMTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
if not args:
    sys.exit(2)
if args[0] == "quickcheck":
    path = args[-1]
    ok = os.path.exists(path) and os.path.getsize(path) > 0
    if os.environ.get("STUB_QUICKCHECK_FAIL") == "1":
        ok = False
    sys.exit(0 if ok else 1)
if args[0] == "view" and "-H" in args:
    path = args[-1]
    sys.exit(0 if os.path.exists(path) and os.path.getsize(path) > 0 else 1)
if args[0] == "view" and "-c" in args:
    print(os.environ.get("STUB_MAPPED", "100"))
    sys.exit(0)
if args[0] == "view":
    out = args[args.index("-o") + 1]
    data = sys.stdin.read()
    with open(out, "w") as fh:
        fh.write(os.environ.get("STUB_BAM_CONTENT", data or "SAMDATA"))
    sys.exit(0)
sys.exit(2)
"""


class FastpPassthroughTests(RuleShellTestBase):
    def test_passthrough_copies_raw_reads_and_handles_rerun(self):
        r1 = self.write_gz("fastp/S1_1.fastq.gz", "@r1\nACGT\n+\nIIII\n")
        r2 = self.write_gz("fastp/S1_2.fastq.gz", "@r2\nTGCA\n+\nIIII\n")
        proc, inputs, outputs = self.assert_run_ok("fastp_passthrough")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), read_gz(self.wd.root / r1))
        self.assertEqual(read_gz(self.wd.root / outputs[1]), read_gz(self.wd.root / r2))
        self.assertFalse(os.path.islink(self.wd.root / outputs[0]))
        # stale output from a prior run must be replaced, not reused. Replace
        # the input inode first (output is a hardlink), then plant a stale
        # distinct output file.
        (self.wd.root / r1).unlink()
        with gzip.open(self.wd.root / r1, "wt") as fh:
            fh.write("@new\nGGGG\n+\nIIII\n")
        (self.wd.root / outputs[0]).unlink()
        self.write(outputs[0], "STALE")
        self.assert_run_ok("fastp_passthrough")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), "@new\nGGGG\n+\nIIII\n")

    def test_passthrough_failure_clears_stale_outputs(self):
        self.write_gz("fastp/S1_2.fastq.gz", "@r2\nTGCA\n+\nIIII\n")
        self.write(outputs := "fastp/S1_1.fastp.fastq.gz", "STALE")
        self.write("fastp/S1_2.fastp.fastq.gz", "STALE")
        proc, _, _ = self.assert_run_fails("fastp_passthrough")
        self.assert_no_path(outputs)
        self.assert_no_path("fastp/S1_2.fastp.fastq.gz")

    def test_passthrough_rejects_corrupt_gzip(self):
        self.write("fastp/S1_1.fastq.gz", "not gzip")
        self.write_gz("fastp/S1_2.fastq.gz", "@r2\nTGCA\n+\nIIII\n")
        self.assert_run_fails("fastp_passthrough")
        self.assert_no_path("fastp/S1_1.fastp.fastq.gz")


class AssemblyRoutingTests(RuleShellTestBase):
    def test_assembly_fastq_routes_trimmed_reads(self):
        self.write_gz("fastp/S1_1.fastp.fastq.gz", "@t1\nAAAA\n+\nIIII\n")
        self.write_gz("fastp/S1_2.fastp.fastq.gz", "@t2\nTTTT\n+\nIIII\n")
        proc, _, outputs = self.assert_run_ok("assembly_fastq")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), "@t1\nAAAA\n+\nIIII\n")
        self.assertEqual(read_gz(self.wd.root / outputs[1]), "@t2\nTTTT\n+\nIIII\n")

    def test_assembly_kraken2_reads_routes_unclassified(self):
        self.write_gz("kraken2/S1.unclassified_1.fastq.gz", "@k1\nCCCC\n+\nIIII\n")
        self.write_gz("kraken2/S1.unclassified_2.fastq.gz", "@k2\nGGGG\n+\nIIII\n")
        proc, _, outputs = self.assert_run_ok("assembly_kraken2_reads")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), "@k1\nCCCC\n+\nIIII\n")
        self.assertEqual(read_gz(self.wd.root / outputs[1]), "@k2\nGGGG\n+\nIIII\n")

    def test_assembly_route_failure_no_stale(self):
        self.write("assembly/reads/S1_1.fastq.gz", "STALE")
        self.write("assembly/reads/S1_2.fastq.gz", "STALE")
        self.assert_run_fails("assembly_fastq")
        self.assert_no_path("assembly/reads/S1_1.fastq.gz")
        self.assert_no_path("assembly/reads/S1_2.fastq.gz")


class NanoporeRouteTests(RuleShellTestBase):
    def test_raw_route(self):
        self.write_gz("fastq/S1.fastq.gz", "@q\nACGT\n+\nIIII\n")
        proc, _, outputs = self.assert_run_ok("nanopore_variants_reads_raw")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), "@q\nACGT\n+\nIIII\n")
        self.assert_no_path("fastq/S1.variants.fastq.gz.tmp")

    def test_kraken2_route(self):
        self.write_gz("kraken2/S1.unclassified.fastq.gz", "@u\nTGCA\n+\nIIII\n")
        proc, _, outputs = self.assert_run_ok("nanopore_variants_reads_kraken2")
        self.assertEqual(read_gz(self.wd.root / outputs[0]), "@u\nTGCA\n+\nIIII\n")

    def test_kraken2_route_failure_clears_stale(self):
        self.write("fastq/S1.variants.fastq.gz", "STALE")
        self.assert_run_fails("nanopore_variants_reads_kraken2")
        self.assert_no_path("fastq/S1.variants.fastq.gz")


class AlignBowtie2Tests(RuleShellTestBase):
    def _setup(self, rule):
        self.py_stub("bowtie2", BOWTIE2_STUB)
        self.py_stub("samtools", SAMTOOLS_STUB)
        for i in (1, 2, 3, 4):
            self.write(f"reference/bowtie2/genome.fa.{i}.bt2", "x")
        for i in (1, 2):
            self.write(f"reference/bowtie2/genome.fa.rev.{i}.bt2", "x")
        self.write_gz("fastp/S1_1.fastp.fastq.gz", "@r1\nA\n+\nI\n")
        self.write_gz("fastp/S1_2.fastp.fastq.gz", "@r2\nT\n+\nI\n")
        self.write_gz("kraken2/S1.unclassified_1.fastq.gz", "@k1\nA\n+\nI\n")
        self.write_gz("kraken2/S1.unclassified_2.fastq.gz", "@k2\nT\n+\nI\n")
        self.args_log = self.wd.root / "bowtie2_args.log"
        return {"STUB_ARGS_LOG": str(self.args_log)}

    def test_align_success_and_inputs(self):
        env = self._setup("align_bowtie2")
        proc, _, outputs = self.assert_run_ok("align_bowtie2", env_extra=env)
        self.assertTrue(self.wd.exists(outputs[0]))
        self.assertIn("reads; of these", self.wd.read(outputs[1]))
        calls = [json.loads(line) for line in self.args_log.read_text().splitlines()]
        self.assertEqual(calls[0][0], "bowtie2")
        self.assertIn("fastp/S1_1.fastp.fastq.gz", calls[0])
        self.assertIn("-1", calls[0])
        # logs the bowtie2 stderr on stdout/stderr too
        self.assertIn("reads; of these", proc.stderr)

    def test_hostfiltered_reads_kraken2_unclassified(self):
        env = self._setup("align_bowtie2_hostfiltered")
        proc, _, outputs = self.assert_run_ok(
            "align_bowtie2_hostfiltered", env_extra=env
        )
        calls = [json.loads(line) for line in self.args_log.read_text().splitlines()]
        self.assertIn("kraken2/S1.unclassified_1.fastq.gz", calls[0])
        self.assertIn("kraken2/S1.unclassified_2.fastq.gz", calls[0])
        self.assertTrue(self.wd.exists(outputs[0]))

    def test_bowtie2_failure_cannot_pass_via_empty_samtools(self):
        env = self._setup("align_bowtie2")
        env.update({"STUB_BOWTIE2_FAIL": "1", "STUB_BAM_CONTENT": "HEADER_ONLY"})
        self.write("variants/bowtie2/S1.bam", "STALE")
        self.write("variants/bowtie2/log/S1.bowtie2.log", "STALE")
        proc, _, outputs = self.assert_run_fails("align_bowtie2", env_extra=env)
        self.assertIn("reads; of these", proc.stderr)
        self.assert_no_path(outputs[0])
        self.assert_no_path(outputs[1])

    def test_zero_mapped_alignments_is_valid_not_tool_failure(self):
        # Upstream keeps a valid header-only BAM and lets min_mapped_reads
        # gates drop the sample; 0 mapped must not fail the align rule.
        env = self._setup("align_bowtie2")
        env["STUB_MAPPED"] = "0"
        env["STUB_BAM_CONTENT"] = "HEADER_ONLY"
        proc, _, outputs = self.assert_run_ok("align_bowtie2", env_extra=env)
        self.assertTrue(self.wd.exists(outputs[0]))
        self.assertTrue(self.wd.exists(outputs[1]))
        self.assertIn("mapped reads: 0", proc.stderr)
        self.assertIn("reads; of these", self.wd.read(outputs[1]))

    def test_invalid_bam_quickcheck_fails(self):
        env = self._setup("align_bowtie2")
        env["STUB_QUICKCHECK_FAIL"] = "1"
        self.assert_run_fails("align_bowtie2", env_extra=env)
        self.assert_no_path("variants/bowtie2/S1.bam")


class PrimerPrepAndCutadaptTests(RuleShellTestBase):
    CUTADAPT_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["cutadapt", *args]) + "\n")
if os.environ.get("STUB_CUTADAPT_FAIL") == "1":
    sys.exit(1)
out = args[args.index("-o") + 1]
paired = args[args.index("-p") + 1]
with open(out, "w") as fh:
    fh.write("TRIMMED1")
with open(paired, "w") as fh:
    fh.write("TRIMMED2")
print("cutadapt log")
"""

    def test_prepare_primer_fasta_default_and_passthrough(self):
        self.write("reference/primers.fa", ">p1\nACGT\n>p2\nTTTT\n")
        self.assert_run_ok("prepare_primer_fasta")
        out = self.wd.root / "assembly/cutadapt/adapters.sub.fa"
        self.assertIn(">p1\nXACGT\n", out.read_text())
        self.assertIn(">p2\nXTTTT\n", out.read_text())
        proc, _, _ = self.assert_run_ok(
            "prepare_primer_fasta", config={"skip_noninternal_primers": True}
        )
        self.assertEqual(
            out.read_text(),
            ">p1\nACGT\n>p2\nTTTT\n",
        )

    def test_cutadapt_default_5prime_flags(self):
        self.py_stub("cutadapt", self.CUTADAPT_STUB)
        self.write_gz("assembly/reads/S1_1.fastq.gz", "@r1\nA\n+\nI\n")
        self.write_gz("assembly/reads/S1_2.fastq.gz", "@r2\nT\n+\nI\n")
        self.write("assembly/cutadapt/adapters.sub.fa", ">p\nXACGT\n")
        log = self.wd.root / "cutadapt_args.log"
        proc, _, outputs = self.assert_run_ok(
            "cutadapt", env_extra={"STUB_ARGS_LOG": str(log)}
        )
        args = json.loads(log.read_text().splitlines()[0])
        self.assertIn("-g", args)
        self.assertIn("-G", args)
        self.assertIn("file:assembly/cutadapt/adapters.sub.fa", args)
        self.assertNotIn("-a", args)
        self.assertNotIn("-A", args)
        self.assertEqual(self.wd.read(outputs[0]), "TRIMMED1")
        self.assertEqual(self.wd.read(outputs[2]), "cutadapt log\n")

    def test_cutadapt_threeprime_flags(self):
        self.py_stub("cutadapt", self.CUTADAPT_STUB)
        self.write_gz("assembly/reads/S1_1.fastq.gz", "@r1\nA\n+\nI\n")
        self.write_gz("assembly/reads/S1_2.fastq.gz", "@r2\nT\n+\nI\n")
        self.write("assembly/cutadapt/adapters.sub.fa", ">p\nXACGT\n")
        log = self.wd.root / "cutadapt_args.log"
        self.assert_run_ok(
            "cutadapt",
            config={"threeprime_adapters": True},
            env_extra={"STUB_ARGS_LOG": str(log)},
        )
        args = json.loads(log.read_text().splitlines()[0])
        self.assertIn("-a", args)
        self.assertIn("-A", args)
        self.assertNotIn("-g", args)
        self.assertNotIn("-G", args)

    def test_cutadapt_failure_clears_stale(self):
        self.py_stub("cutadapt", self.CUTADAPT_STUB)
        self.write_gz("assembly/reads/S1_1.fastq.gz", "@r1\nA\n+\nI\n")
        self.write_gz("assembly/reads/S1_2.fastq.gz", "@r2\nT\n+\nI\n")
        self.write("assembly/cutadapt/adapters.sub.fa", ">p\nXACGT\n")
        self.write("assembly/cutadapt/S1_1.trim.fastq.gz", "STALE")
        self.assert_run_fails(
            "cutadapt", env_extra={"STUB_CUTADAPT_FAIL": "1"}
        )
        self.assert_no_path("assembly/cutadapt/S1_1.trim.fastq.gz")
