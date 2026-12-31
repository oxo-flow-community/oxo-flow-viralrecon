"""Executed shell tests for iVar/bcftools variant rules and ivar_to_vcf."""

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

from rule_test_base import RuleShellTestBase, PY


IVAR_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["ivar", *args]) + "\n")
if os.environ.get("STUB_IVAR_FAIL") == "1":
    sys.exit(1)
sub = args[0]
if sub == "trim":
    prefix = args[args.index("-p") + 1]
    with open(prefix + ".bam", "w") as fh:
        fh.write("TRIMMED_BAM")
    print("ivar trim log")
elif sub == "variants":
    prefix = args[args.index("-p") + 1]
    sys.stdin.read()
    with open(prefix + ".tsv", "w") as fh:
        fh.write("REGION\tPOS\tREF\tALT\tALT_FREQ\ncustom\t100\tA\tT\t0.5\n")
    print("ivar variants log")
elif sub == "consensus":
    prefix = args[args.index("-p") + 1]
    sys.stdin.read()
    with open(prefix + ".fa", "w") as fh:
        if os.environ.get("STUB_IVAR_HEADER_ONLY") == "1":
            fh.write(">custom_contig\n")
        elif os.environ.get("STUB_IVAR_NO_HEADER") == "1":
            fh.write("ACGTACGTAC\n")
        else:
            fh.write(">custom_contig\nACGTACGTAC\n")
    print("ivar consensus log")
else:
    sys.exit(2)
"""

SAMTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write("samtools " + " ".join(args) + "\n")
if not args:
    sys.exit(2)
if args[0] == "mpileup":
    if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
        print("custom\t100\t.\tA\t30\t0\t60\t0\t0\t0")
        sys.exit(1)
    print("custom\t100\t.\tA\t30\t0\t60\t0\t0\t0")
    sys.exit(0)
if args[0] == "view":
    if "-c" in args:
        print(os.environ.get("STUB_MAPPED", "100")); sys.exit(0)
    out = args[args.index("-o") + 1]
    if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
        sys.exit(1)
    with open(out, "w") as fh:
        fh.write("BAM")
    sys.exit(0)
if args[0] == "quickcheck":
    p = args[-1]; sys.exit(0 if os.path.exists(p) and os.path.getsize(p) > 0 else 1)
if args[0] == "index":
    p = args[-1]
    with open(p + ".bai", "w") as fh:
        fh.write("BAI")
    sys.exit(0)
if args[0] in ("stats", "flagstat", "idxstats"):
    p = args[-1]
    if not os.path.exists(p):
        sys.exit(1)
    print("samtools " + args[0] + " output")
    sys.exit(0)
sys.exit(2)
"""

BCFTOOLS_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write("bcftools " + " ".join(args) + "\n")
if not args:
    sys.exit(2)
sub = args[0]
if os.environ.get("STUB_BCFTOOLS_FAIL_SUB") == sub:
    sys.exit(1)
if sub in ("mpileup", "call", "reheader"):
    if sub != "mpileup":
        data = sys.stdin.read()
        sys.stdout.write(data or "VCFDATA")
    else:
        sys.stdout.write("VCFDATA")
    sys.exit(0)
if sub == "view":
    if "-h" in args:
        p = args[-1]
        try:
            with gzip.open(p, "rt") as fh:
                fh.readline()
        except Exception:
            sys.exit(1)
        print("##fileformat=VCFv4.2")
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        sys.exit(0)
    if "--output-file" in args:
        p = args[args.index("--output-file") + 1]
        sys.stdin.read()
        with gzip.open(p, "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        sys.exit(0)
    sys.exit(2)
if sub == "filter":
    p = args[args.index("--output") + 1]
    with gzip.open(p, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    sys.exit(0)
if sub == "norm":
    p = args[args.index("--output") + 1]
    with gzip.open(p, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    sys.exit(0)
if sub == "sort":
    p = args[args.index("--output") + 1]
    with gzip.open(p, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    sys.exit(0)
if sub == "stats":
    p = args[-1]
    if not os.path.exists(p):
        sys.exit(1)
    print("# bcftools stats")
    sys.exit(0)
sys.exit(2)
"""

TABIX_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_TABIX_FAIL") == "1":
    sys.exit(1)
paths = [a for a in args if not a.startswith("-") and a not in ("vcf", "vcf.gz")]
if not paths:
    sys.exit(2)
p = paths[-1]
if not os.path.exists(p):
    sys.exit(1)
with open(p + ".tbi", "w") as fh:
    fh.write("TBI")
"""

BGZIP_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
paths = []
skip = False
for a in args:
    if skip:
        skip = False
        continue
    if a in ("-@", "-p"):
        skip = True
        continue
    if not a.startswith("-") and a != "c":
        paths.append(a)
data = open(paths[0], "rb").read() if paths else sys.stdin.buffer.read()
if os.environ.get("STUB_BGZIP_FAIL") == "1":
    sys.exit(1)
sys.stdout.buffer.write(gzip.compress(data))
"""


class IvarTrimTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("ivar", IVAR_STUB)
        self.write("variants/bowtie2/S1.sorted.bam", "BAM")
        self.write("reference/primers.bed", self.wd.read("reference/primers.bed"))
        self.args_log = self.wd.root / "ivar_args.log"
        return {"STUB_ARGS_LOG": str(self.args_log)}

    def test_default_args_and_outputs(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("ivar_trim", env_extra=env)
        args = json.loads(self.args_log.read_text().splitlines()[0])
        self.assertEqual(args[0], "ivar")
        self.assertEqual(args[1], "trim")
        self.assertIn("-e", args)
        self.assertIn("-m", args)
        self.assertEqual(args[args.index("-m") + 1], "30")
        self.assertIn("-q", args)
        self.assertEqual(args[args.index("-q") + 1], "20")
        prefix = args[args.index("-p") + 1]
        self.assertNotEqual(os.path.dirname(prefix), str(self.wd.root))
        self.assertEqual(self.wd.read(outputs[0]), "TRIMMED_BAM")
        self.assertEqual(self.wd.read(outputs[1]), "ivar trim log\n")

    def test_noprimer_and_offset_branches(self):
        env = self._setup()
        self.assert_run_ok(
            "ivar_trim",
            config={"ivar_trim_noprimer": True, "ivar_trim_offset": "3"},
            env_extra=env,
        )
        args = json.loads(self.args_log.read_text().splitlines()[0])
        self.assertNotIn("-e", args)
        self.assertIn("-x", args)
        self.assertEqual(args[args.index("-x") + 1], "3")

    def test_failure_with_stale_cwd_file_is_not_green(self):
        env = self._setup()
        env["STUB_IVAR_FAIL"] = "1"
        # stale cwd artifact an unguarded `mv {sample}.ivar_trim.bam` would publish
        self.write("S1.ivar_trim.bam", "STALE_CWD_BAM")
        self.write("variants/bowtie2/S1.ivar_trim.bam", "STALE_OUT")
        self.assert_run_fails("ivar_trim", env_extra=env)
        self.assert_no_path("variants/bowtie2/S1.ivar_trim.bam")
        self.assert_no_path("variants/bowtie2/log/S1.ivar_trim.ivar.log")


class CallVariantsIvarTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("samtools", SAMTOOLS_STUB)
        self.py_stub("ivar", IVAR_STUB)
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.write("reference/genome.gff", "##gff-version 3\n")
        self.args_log = self.wd.root / "ivar_args.log"
        return {"STUB_ARGS_LOG": str(self.args_log)}

    def test_save_mpileup_false_placeholder_and_tsv(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("call_variants_ivar", env_extra=env)
        self.assertEqual(self.wd.read(outputs[1]), "")
        self.assertIn("REGION", self.wd.read(outputs[0]))
        args = json.loads(self.args_log.read_text().splitlines()[-1])
        self.assertNotIn("|", args)
        self.assertNotIn("tee", args)

    def test_save_mpileup_true_tees_real_stream(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "call_variants_ivar", config={"save_mpileup": True}, env_extra=env
        )
        self.assertIn("custom\t100", self.wd.read(outputs[1]))
        self.assertIn("REGION", self.wd.read(outputs[0]))

    def test_failure_clears_stale_outputs(self):
        env = self._setup()
        env["STUB_SAMTOOLS_FAIL"] = "1"
        self.write("S1.tsv", "STALE_CWD_TSV")
        self.write("variants/ivar/S1.tsv", "STALE")
        self.write("variants/ivar/S1.mpileup", "STALE")
        self.assert_run_fails("call_variants_ivar", env_extra=env)
        self.assert_no_path("variants/ivar/S1.tsv")
        self.assert_no_path("variants/ivar/S1.mpileup")


class BcftoolsVariantTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("bcftools", BCFTOOLS_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.py_stub("bgzip", BGZIP_STUB)
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM")
        self.write("variants/bowtie2/S1.sorted.bam", "BAM")
        self.write("variants/ivar/S1.orig.vcf.gz", "ORIG")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.args_log = self.wd.root / "bcf_args.log"
        return {"STUB_ARGS_LOG": str(self.args_log)}

    def test_call_variants_bcftools_both_branches(self):
        for rule in ("call_variants_bcftools", "call_variants_bcftools_wgs"):
            env = self._setup()
            proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
            self.assertTrue(self.wd.exists(outputs[0]))
            with gzip.open(self.wd.root / outputs[0], "rt") as fh:
                self.assertIn("#CHROM", fh.read())
            # sample name list was staged in scratch, not repo root
            self.assert_no_path("S1.sample_name.list")

    def test_call_variants_bcftools_pipeline_failure(self):
        env = self._setup()
        env["STUB_BCFTOOLS_FAIL_SUB"] = "reheader"
        self.write("variants/ivar/S1.orig.vcf.gz", "STALE")
        self.assert_run_fails("call_variants_bcftools", env_extra=env)
        self.assert_no_path("variants/ivar/S1.orig.vcf.gz")

    def test_norm_vcf_bcftools_success_and_failure(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("norm_vcf_bcftools", env_extra=env)
        for out in outputs:
            self.assertTrue(self.wd.exists(out), out)
        env = self._setup()
        env["STUB_BCFTOOLS_FAIL_SUB"] = "norm"
        self.assert_run_fails("norm_vcf_bcftools", env_extra=env)
        self.assert_no_path("variants/ivar/S1.sorted.vcf.gz")

    def test_sort_vcf_zero_and_nonzero(self):
        env = self._setup()
        self.write("variants/ivar/S1.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\n")
        proc, _, outputs = self.assert_run_ok("sort_vcf", env_extra=env)
        with gzip.open(self.wd.root / outputs[0], "rt") as fh:
            self.assertIn("#CHROM", fh.read())
        env = self._setup()
        self.write("variants/ivar/S1.vcf", "##fileformat=VCFv4.2\n#CHROM\tPOS\ncustom\t100\t.\tA\tT\t.\tPASS\t.\n")
        proc, _, outputs = self.assert_run_ok("sort_vcf", env_extra=env)
        self.assertTrue(self.wd.exists(outputs[2]))


class IvarToVcfShellTests(RuleShellTestBase):
    TSV_HEADER = (
        "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\t"
        "ALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\tGFF_FEATURE\tREF_CODON\t"
        "REF_AA\tALT_CODON\tALT_AA\tPOS_AA\n"
    )
    ROW = (
        "custom_contig\t100\tA\tT\t60\t30\t35\t40\t20\t35\t0.40\t100\t0.01\tTRUE\t"
        "CDS\tAAA\tK\tATA\tI\t5\n"
    )

    def _setup(self, rows):
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.write("test/custom.fa", ">custom_contig\nACGTACGTAC\n")
        self.write("variants/ivar/S1.tsv", self.TSV_HEADER + rows)
        return {"reference/genome.fa": "reference/genome.fa"}

    def test_nonzero_variant_conversion_custom_contig(self):
        self._setup(self.ROW)
        proc, _, outputs = self.assert_run_ok(
            "ivar_to_vcf",
            input_override={1: "test/custom.fa"},
            config={"platform": "illumina"},
        )
        self.assertTrue(self.wd.exists(outputs[0]))
        vcf = self.wd.read(outputs[0])
        self.assertIn("##contig=<ID=custom_contig,length=10>", vcf)
        self.assertNotIn("NC_045512.2", vcf)
        self.assertIn("custom_contig\t100", vcf)
        self.assertTrue(self.wd.exists(outputs[1]))
        self.assertIn("ivar_variants", self.wd.read(outputs[2]))

    def test_zero_variant_derives_contig_from_reference(self):
        self._setup("")
        proc, _, outputs = self.assert_run_ok(
            "ivar_to_vcf", input_override={1: "test/custom.fa"}
        )
        vcf = self.wd.read(outputs[0])
        self.assertIn("##contig=<ID=custom_contig,length=10>", vcf)
        self.assertNotIn("NC_045512.2", vcf)
        self.assertIn("#CHROM\tPOS", vcf)
        self.assertIn("0 variants", self.wd.read(outputs[1]))

    def test_zero_variant_multicontig_contig_headers(self):
        self._setup("")
        self.write("test/multi.fa", ">ctg_a desc\nACGT\nAC\n>ctg_b\nTT\n")
        proc, _, outputs = self.assert_run_ok(
            "ivar_to_vcf", input_override={1: "test/multi.fa"}
        )
        vcf = self.wd.read(outputs[0])
        self.assertIn("##contig=<ID=ctg_a,length=6>", vcf)
        self.assertIn("##contig=<ID=ctg_b,length=2>", vcf)

    def test_python_partial_output_failure_is_not_green(self):
        self._setup(self.ROW)
        # A broken converter that writes partial output then exits non-zero.
        self.wd.set_python(
            f"""#!{PY}
import sys
open(sys.argv[2], "w").write("PARTIAL")
sys.exit(1)
"""
        )
        self.write("variants/ivar/S1.vcf", "STALE")
        self.write("variants/ivar/S1.variant_counts.log", "STALE")
        self.write("variants/ivar/S1.variant_counts_mqc.tsv", "STALE")
        proc, _, outputs = self.assert_run_fails("ivar_to_vcf")
        for out in outputs:
            self.assert_no_path(out)

    def test_empty_tsv_zero_branch_and_stale_cleanup(self):
        self._setup("")
        self.write("variants/ivar/S1.vcf", "STALE")
        self.assert_run_ok("ivar_to_vcf", input_override={1: "test/custom.fa"})
        self.assertNotIn("STALE", self.wd.read("variants/ivar/S1.vcf"))


class ConsensusIvarTests(RuleShellTestBase):
    OUT = "variants/ivar/consensus/bcftools/S1.consensus.fa"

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

    def _setup(self):
        self.py_stub("samtools", SAMTOOLS_STUB)
        self.py_stub("ivar", IVAR_STUB)
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM")
        self.write("variants/bowtie2/S1.sorted.bam", "BAM")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        log = self.wd.root / "args.log"
        if log.exists():
            log.unlink()
        return {"STUB_ARGS_LOG": str(log)}, log

    def test_both_consensus_ivar_branches(self):
        for rule in ("consensus_ivar", "consensus_ivar_wgs"):
            with self.subTest(rule=rule):
                env, log = self._setup()
                self.write(self.OUT, "STALE\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(self.wd.read(outputs[0]),
                                 ">custom_contig\nACGTACGTAC\n")
                lines = log.read_text().splitlines()
                ivar_calls = [json.loads(x) for x in lines if x.startswith("[")]
                self.assertEqual(len(ivar_calls), 1, lines)
                args = ivar_calls[0]
                self.assertEqual(args[1], "consensus")
                for flag, val in (("-t", "0.75"), ("-q", "20"),
                                  ("-m", "10"), ("-n", "N")):
                    self.assertEqual(args[args.index(flag) + 1], val)
                prefix = args[args.index("-p") + 1]
                self.assertTrue(prefix.startswith(str(self.tmpdir) + os.sep), prefix)
                rel = Path(prefix).relative_to(self.tmpdir)
                self.assertTrue(rel.parts[0].startswith("consensus_ivar_S1."),
                                prefix)
                self.assertEqual(rel.parts[-1], "S1.consensus")
                self.assert_scratch_clean()

    def test_failure_with_stale_cwd_fasta(self):
        env, log = self._setup()
        self.py_stub("ivar", IVAR_STUB)
        self.write("S1.consensus.fa", ">STALE\nAAAA\n")
        self.write(self.OUT, ">STALE\n")
        self.assert_run_fails("consensus_ivar", env_extra=env | {
            "STUB_IVAR_FAIL": "1"})
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_and_bad_inputs_fail_closed(self):
        for rule in ("consensus_ivar", "consensus_ivar_wgs"):
            for case in ("missing-bam", "missing-ref", "bad-ref"):
                with self.subTest(rule=rule, case=case):
                    env, log = self._setup()
                    if case == "missing-bam":
                        os.unlink(self.wd.root / "variants/bowtie2/S1.ivar_trim.sorted.bam")
                        os.unlink(self.wd.root / "variants/bowtie2/S1.sorted.bam")
                    elif case == "missing-ref":
                        os.unlink(self.wd.root / "reference/genome.fa")
                    else:
                        self.write("reference/genome.fa", "ACGTACGT\n")
                    self.write(self.OUT, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_no_path(self.OUT)
                    self.assert_scratch_clean()

    def test_bad_fasta_outputs_fail_closed(self):
        for key in ("STUB_IVAR_HEADER_ONLY", "STUB_IVAR_NO_HEADER"):
            with self.subTest(key=key):
                env, log = self._setup()
                env[key] = "1"
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("consensus_ivar", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_IVAR_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        shell, _, _, _ = self.wd.expand("consensus_ivar")
        mutated = self.remove_clear_line(shell)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")
        self.assert_scratch_clean()

    def test_output_guard_mutation_accepts_header_only_fasta(self):
        env, log = self._setup()
        env["STUB_IVAR_HEADER_ONLY"] = "1"
        shell, _, _, _ = self.wd.expand("consensus_ivar")
        mutated, removed = self.remove_guard_lines(shell, "consensus_ivar")
        self.assertGreaterEqual(removed, 4)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.read(self.OUT), ">custom_contig\n")
        self.assert_scratch_clean()


if __name__ == "__main__":
    import unittest
    unittest.main()
