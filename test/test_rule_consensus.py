"""Executed shell tests for consensus, filter and nanopore VCF/BAM rules."""

import gzip
import json
import os
import subprocess

from rule_test_base import RuleShellTestBase, PY


CONSENSUS_SAMTOOLS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["samtools", *args]) + "\n")
if not args:
    sys.exit(2)
if args[0] == "mpileup":
    if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
        sys.exit(1)
    print("custom_contig\t5\t.\t3\t0\t3\t0\t0\t0\t0")
    sys.exit(0)
sys.exit(2)
"""

CONSENSUS_BEDTOOLS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bedtools", *args]) + "\n")
if not args:
    sys.exit(2)
if os.environ.get("STUB_BEDTOOLS_FAIL_SUB") == args[0]:
    sys.exit(1)
if args[0] == "merge":
    src = args[args.index("-i") + 1]
    sys.stdout.write(open(src).read())
elif args[0] == "maskfasta":
    fi = args[args.index("-fi") + 1]
    fo = args[args.index("-fo") + 1]
    with open(fo, "w") as out, open(fi) as inp:
        out.write(inp.read())
else:
    sys.exit(2)
"""

CONSENSUS_BCFTOOLS_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bcftools", *args]) + "\n")
if not args:
    sys.exit(2)
sub = args[0]
if os.environ.get("STUB_BCFTOOLS_FAIL_SUB") == sub:
    sys.exit(1)
if sub == "consensus":
    sys.stdin.read()
    if os.environ.get("STUB_BCFTOOLS_CONSENSUS_HEADER_ONLY") == "1":
        print(">custom_contig")
        sys.exit(0)
    if os.environ.get("STUB_BCFTOOLS_CONSENSUS_NO_HEADER") == "1":
        print("ACGTACGTAC")
        sys.exit(0)
    print(">custom_contig")
    print("ACGTACGTAC")
    sys.exit(0)
if sub == "filter":
    p = args[args.index("--output") + 1]
    if os.environ.get("STUB_BCFTOOLS_FILTER_OMIT") == "1":
        sys.exit(0)
    with gzip.open(p, "wt") as fh:
        if os.environ.get("STUB_BCFTOOLS_FILTER_EMPTY") != "1":
            if os.environ.get("STUB_BCFTOOLS_FILTER_BAD_HEADER") == "1":
                fh.write("NOT_A_VCF\n")
            else:
                fh.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                    "chr1\t241\t.\tC\tT\t.\tPASS\t.\n")
    sys.exit(0)
if sub == "view" and "-h" in args:
    p = args[-1]
    if os.environ.get("STUB_BCFTOOLS_VIEW_FAIL") == "1":
        sys.exit(1)
    try:
        with gzip.open(p, "rt") as fh:
            fh.readline()
    except Exception:
        sys.exit(1)
    print("##fileformat=VCFv4.2")
    if os.environ.get("STUB_BCFTOOLS_VIEW_BAD_HEADER") != "1":
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    sys.exit(0)
sys.exit(2)
"""

TABIX_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_TABIX_FAIL") == "1":
    sys.exit(1)
paths = [a for a in args if not a.startswith("-") and a not in ("vcf", "vcf.gz")]
p = paths[-1]
if not os.path.exists(p):
    sys.exit(1)
open(p + ".tbi", "w").write("TBI")
"""

BGZIP_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
paths = [a for a in args if not a.startswith("-") and a != "c"]
data = open(paths[0], "rb").read() if paths else sys.stdin.buffer.read()
if os.environ.get("STUB_BGZIP_FAIL") == "1":
    sys.exit(1)
sys.stdout.buffer.write(gzip.compress(data))
"""

VCFUNIQ_STUB = r"""
import os, sys
if os.environ.get("STUB_VCFUNIQ_FAIL") == "1":
    sys.exit(1)
path = sys.argv[-1]
sys.stdout.write(open(path).read())
"""

FILTER_BAM_SAMTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
if not args:
    sys.exit(2)
if args[0] == "view":
    if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
        sys.exit(1)
    out = args[args.index("-o") + 1]
    open(out, "w").write("BAM")
elif args[0] == "quickcheck":
    p = args[-1]
    sys.exit(0 if os.path.exists(p) and os.path.getsize(p) > 0 else 1)
elif args[0] == "index":
    p = args[-1]
    open(p + ".bai", "w").write("BAI")
elif args[0] in ("stats", "flagstat", "idxstats"):
    p = args[-1]
    if not os.path.exists(p):
        sys.exit(1)
    print("stats " + args[0])
else:
    sys.exit(2)
"""


class ConsensusBase(RuleShellTestBase):
    def setUp(self):
        super().setUp()
        self.tmpdir = self.wd.root / "tmp"
        self.tmpdir.mkdir(exist_ok=True)
        self.wd.env["TMPDIR"] = str(self.tmpdir)

    def assert_scratch_clean(self):
        self.assertEqual(list(self.tmpdir.iterdir()), [],
                         f"scratch leftover under {self.tmpdir}")

    def run_custom_shell(self, shell, env_extra=None):
        script = self.wd.root / "_mutated_rule.sh"
        script.write_text(shell)
        env = self.wd.env.copy()
        if env_extra:
            env.update({k: str(v) for k, v in env_extra.items()})
        return subprocess.run(["bash", str(script)], cwd=self.wd.root, env=env,
                              capture_output=True, text=True, timeout=120)

    @staticmethod
    def remove_guard_lines(shell, rule):
        kept = []
        removed = 0
        marker = f'|| {{ echo "{rule}:'
        for line in shell.splitlines(keepends=True):
            if marker in line:
                removed += 1
                kept.append(":\n")
                continue
            kept.append(line)
        assert removed > 0, f"no guard lines found for {rule}"
        return "".join(kept), removed

    def remove_clear_line(self, shell):
        candidates = [line for line in shell.splitlines(keepends=True)
                      if line.startswith("rm -f -- ")]
        self.assertEqual(len(candidates), 1, candidates)
        return shell.replace(candidates[0], ":\n", 1)

    def read_calls(self, log):
        return [json.loads(line) for line in log.read_text().splitlines()]

    def assert_single_fasta_record(self, text, header, sequence):
        lines = text.splitlines()
        self.assertEqual(len([x for x in lines if x.startswith(">")]), 1, lines)
        self.assertEqual(lines[0], header)
        self.assertEqual("".join(x for x in lines[1:] if x), sequence)


class ConsensusCallTests(ConsensusBase):
    OUT = "variants/ivar/consensus/bcftools/S1.consensus.fa"

    def _setup(self):
        self.py_stub("samtools", CONSENSUS_SAMTOOLS_STUB)
        self.py_stub("bedtools", CONSENSUS_BEDTOOLS_STUB)
        self.py_stub("bcftools", CONSENSUS_BCFTOOLS_STUB)
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM")
        self.write("variants/bowtie2/S1.sorted.bam", "BAM")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.wd.root.joinpath("variants/ivar/consensus/bcftools").mkdir(parents=True, exist_ok=True)
        vcf = self.wd.root / "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz"
        with gzip.open(vcf, "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        log = self.wd.root / "bcftools.log"
        if log.exists():
            log.unlink()
        return {"STUB_ARGS_LOG": str(log)}, log

    def test_both_consensus_call_branches(self):
        for rule in ("consensus_call", "consensus_call_wgs"):
            with self.subTest(rule=rule):
                env, log = self._setup()
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assert_single_fasta_record(
                    self.wd.read(outputs[0]), ">S1 custom_contig", "ACGTACGTAC")
                calls = self.read_calls(log)
                tools = [c[0] for c in calls]
                self.assertEqual(
                    tools, ["samtools", "bedtools", "bedtools", "bcftools"])
                self.assertIn("mpileup", calls[0])
                self.assertIn("merge", calls[1])
                self.assertIn("maskfasta", calls[2])
                self.assertEqual(calls[3][1:2], ["consensus"])
                self.assertEqual(calls[3][-1], "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz")
                self.assert_no_path("S1.lowcov_positions.txt")
                self.assert_no_path("S1.masked.fa")
                self.assert_scratch_clean()

    def test_consensus_pipeline_failure_not_green(self):
        self._setup()
        self.write(self.OUT, "STALE")
        proc, _, outputs = self.assert_run_fails(
            "consensus_call", env_extra={"STUB_BCFTOOLS_FAIL_SUB": "consensus"}
        )
        self.assert_no_path(outputs[0])
        self.assert_scratch_clean()

    def test_consensus_mpileup_failure_not_green(self):
        self._setup()
        self.assert_run_fails("consensus_call", env_extra={"STUB_SAMTOOLS_FAIL": "1"})
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_and_corrupt_inputs_fail_closed(self):
        for rule in ("consensus_call", "consensus_call_wgs"):
            for case in ("missing-bam", "missing-vcf", "corrupt-vcf", "missing-fasta"):
                with self.subTest(rule=rule, case=case):
                    env, log = self._setup()
                    if case == "missing-bam":
                        os.unlink(self.wd.root / "variants/bowtie2/S1.ivar_trim.sorted.bam")
                        os.unlink(self.wd.root / "variants/bowtie2/S1.sorted.bam")
                    elif case == "missing-vcf":
                        os.unlink(self.wd.root / "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz")
                    elif case == "corrupt-vcf":
                        self.write("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz", "not-gzip\n")
                    else:
                        os.unlink(self.wd.root / "reference/genome.fa")
                    self.write(self.OUT, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_no_path(self.OUT)
                    self.assert_scratch_clean()

    def test_bad_fasta_outputs_fail_closed(self):
        for key in ("STUB_BCFTOOLS_CONSENSUS_HEADER_ONLY",
                    "STUB_BCFTOOLS_CONSENSUS_NO_HEADER"):
            with self.subTest(key=key):
                env, log = self._setup()
                env[key] = "1"
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("consensus_call", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_FAIL_SUB"] = "consensus"
        self.write(self.OUT, "STALE\n")
        shell, _, _, _ = self.wd.expand("consensus_call")
        mutated = self.remove_clear_line(shell)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")
        self.assert_scratch_clean()

    def test_output_guard_mutation_accepts_header_only_fasta(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_CONSENSUS_HEADER_ONLY"] = "1"
        shell, _, _, _ = self.wd.expand("consensus_call")
        mutated, removed = self.remove_guard_lines(shell, "consensus_call")
        self.assertGreaterEqual(removed, 4)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.read(self.OUT), ">S1 custom_contig\n")
        self.assert_scratch_clean()


class ConsensusFilterTests(ConsensusBase):
    INPUT = "variants/ivar/S1.sorted.vcf.gz"
    OUTS = [
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz",
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz.tbi",
    ]
    INCLUDE = {
        "consensus_filter": "FORMAT/ALT_FREQ >= 0.75",
        "consensus_filter_bcftools": "FORMAT/AD[:1] / FORMAT/DP >= 0.75",
    }

    def _setup(self):
        self.py_stub("bcftools", CONSENSUS_BCFTOOLS_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.write_gz(
            self.INPUT,
            "##fileformat=VCFv4.2\n"
            "##FORMAT=<ID=ALT_FREQ,Number=1,Type=Float,Description=\"alt freq\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr1\t241\t.\tC\tT\t.\tPASS\t.\tGT:ALT_FREQ\t0/1:0.9\n")
        log = self.wd.root / "bcftools.log"
        if log.exists():
            log.unlink()
        return {"STUB_ARGS_LOG": str(log)}, log

    def test_both_filter_branches(self):
        for rule in ("consensus_filter", "consensus_filter_bcftools"):
            with self.subTest(rule=rule):
                env, log = self._setup()
                for out in self.OUTS:
                    self.write(out, "STALE\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                for out in outputs:
                    self.assertTrue(self.wd.exists(out), out)
                with gzip.open(self.wd.root / outputs[0], "rt") as fh:
                    lines = fh.read().splitlines()
                self.assertTrue(lines[0].startswith("##fileformat=VCF"))
                self.assertTrue(any(x.startswith("#CHROM\tPOS") for x in lines), lines)
                records = [x for x in lines if not x.startswith("#")]
                self.assertEqual(len(records), 1, records)
                self.assertIn("chr1\t241", records[0])
                self.assertTrue(self.wd.exists(outputs[1]), outputs[1])
                calls = self.read_calls(log)
                self.assertEqual([c[1] for c in calls], ["filter", "view"])
                filt = calls[0]
                self.assertEqual(
                    filt[filt.index("--include") + 1],
                    self.INCLUDE[rule])
                self.assertEqual(filt[-1], self.INPUT)
                self.assertEqual(calls[1][1:3], ["view", "-h"])
                self.assert_scratch_clean()

    def test_filter_failure_clears_stale(self):
        env, log = self._setup()
        for out in self.OUTS:
            self.write(out, "STALE\n")
        self.assert_run_fails("consensus_filter", env_extra=env | {
            "STUB_BCFTOOLS_FAIL_SUB": "filter"})
        for out in self.OUTS:
            self.assert_no_path(out)
        self.assert_scratch_clean()

    def test_missing_and_corrupt_inputs_fail_closed(self):
        for rule in ("consensus_filter", "consensus_filter_bcftools"):
            for case in ("missing", "corrupt"):
                with self.subTest(rule=rule, case=case):
                    env, log = self._setup()
                    p = self.wd.root / self.INPUT
                    if case == "missing":
                        os.unlink(p)
                    else:
                        p.write_text("not-gzip\n")
                    for out in self.OUTS:
                        self.write(out, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    for out in self.OUTS:
                        self.assert_no_path(out)
                    self.assert_scratch_clean()

    def test_bad_output_header_fails_closed(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_VIEW_BAD_HEADER"] = "1"
        for out in self.OUTS:
            self.write(out, "STALE\n")
        self.assert_run_fails("consensus_filter", env_extra=env)
        for out in self.OUTS:
            self.assert_no_path(out)
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_FAIL_SUB"] = "filter"
        for out in self.OUTS:
            self.write(out, "STALE\n")
        shell, _, _, _ = self.wd.expand("consensus_filter")
        mutated = self.remove_clear_line(shell)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for out in self.OUTS:
            self.assertEqual(self.wd.read(out), "STALE\n")
        self.assert_scratch_clean()

    def test_output_guard_mutation_accepts_missing_chrom_header(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_VIEW_BAD_HEADER"] = "1"
        shell, _, _, _ = self.wd.expand("consensus_filter")
        mutated, removed = self.remove_guard_lines(shell, "consensus_filter")
        self.assertGreaterEqual(removed, 4)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.wd.exists(self.OUTS[0]))
        self.assert_scratch_clean()


class NanoporeVcfRulesTests(RuleShellTestBase):
    def test_vcfuniq_success_and_failure(self):
        self.py_stub("vcfuniq", VCFUNIQ_STUB)
        self.py_stub("bgzip", BGZIP_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.write("variants/artic_minion/S1.pass.vcf.gz", "PASSVCF\n")
        proc, _, outputs = self.assert_run_ok("vcfuniq_nanopore")
        with gzip.open(self.wd.root / outputs[0], "rt") as fh:
            self.assertEqual(fh.read(), "PASSVCF\n")
        self.assertTrue(self.wd.exists(outputs[1]))
        self.write("variants/ivar/S1.sorted.vcf.gz", "STALE")
        self.assert_run_fails(
            "vcfuniq_nanopore", env_extra={"STUB_VCFUNIQ_FAIL": "1"}
        )
        self.assert_no_path("variants/ivar/S1.sorted.vcf.gz")

    def test_filter_bam_nanopore_success_failure(self):
        self.py_stub("samtools", FILTER_BAM_SAMTOOLS_STUB)
        self.write("variants/artic_minion/S1.sorted.bam", "BAM")
        proc, _, outputs = self.assert_run_ok("filter_bam_samtools_nanopore")
        for out in outputs:
            self.assertTrue(self.wd.exists(out), out)
        self.assert_run_fails(
            "filter_bam_samtools_nanopore", env_extra={"STUB_SAMTOOLS_FAIL": "1"}
        )
        self.assert_no_path("variants/bowtie2/S1.mapped.sorted.bam")


if __name__ == "__main__":
    import unittest
    unittest.main()
