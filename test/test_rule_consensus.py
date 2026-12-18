"""Executed shell tests for consensus, filter and nanopore VCF/BAM rules."""

import gzip
import json
import os

from rule_test_base import RuleShellTestBase, PY


CONSENSUS_SAMTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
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
import os, sys
args = sys.argv[1:]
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
import gzip, os, sys
args = sys.argv[1:]
if not args:
    sys.exit(2)
sub = args[0]
if os.environ.get("STUB_BCFTOOLS_FAIL_SUB") == sub:
    sys.exit(1)
if sub == "consensus":
    sys.stdin.read()
    print(">custom_contig")
    print("ACGTACGTAC")
    sys.exit(0)
if sub == "filter":
    p = args[args.index("--output") + 1]
    with gzip.open(p, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    sys.exit(0)
if sub == "view" and "-h" in args:
    p = args[-1]
    try:
        with gzip.open(p, "rt") as fh:
            fh.readline()
    except Exception:
        sys.exit(1)
    print("##fileformat=VCFv4.2")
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


class ConsensusCallTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("samtools", CONSENSUS_SAMTOOLS_STUB)
        self.py_stub("bedtools", CONSENSUS_BEDTOOLS_STUB)
        self.py_stub("bcftools", CONSENSUS_BCFTOOLS_STUB)
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM")
        self.write("variants/bowtie2/S1.sorted.bam", "BAM")
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.wd.root.joinpath("variants/ivar/consensus/bcftools").mkdir(parents=True, exist_ok=True)
        with gzip.open(self.wd.root / "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz", "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    def test_both_consensus_call_branches(self):
        for rule in ("consensus_call", "consensus_call_wgs"):
            self._setup()
            proc, _, outputs = self.assert_run_ok(rule)
            self.assertIn(">S1 custom_contig", self.wd.read(outputs[0]))
            self.assert_no_path("S1.lowcov_positions.txt")
            self.assert_no_path("S1.masked.fa")

    def test_consensus_pipeline_failure_not_green(self):
        self._setup()
        self.write("variants/ivar/consensus/bcftools/S1.consensus.fa", "STALE")
        proc, _, outputs = self.assert_run_fails(
            "consensus_call", env_extra={"STUB_BCFTOOLS_FAIL_SUB": "consensus"}
        )
        self.assert_no_path(outputs[0])

    def test_consensus_mpileup_failure_not_green(self):
        self._setup()
        self.assert_run_fails("consensus_call", env_extra={"STUB_SAMTOOLS_FAIL": "1"})
        self.assert_no_path("variants/ivar/consensus/bcftools/S1.consensus.fa")


class ConsensusFilterTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("bcftools", CONSENSUS_BCFTOOLS_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.write("variants/ivar/S1.sorted.vcf.gz", "VCF")

    def test_both_filter_branches(self):
        for rule in ("consensus_filter", "consensus_filter_bcftools"):
            self._setup()
            proc, _, outputs = self.assert_run_ok(rule)
            for out in outputs:
                self.assertTrue(self.wd.exists(out), out)

    def test_filter_failure_clears_stale(self):
        self._setup()
        self.write("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz", "STALE")
        self.assert_run_fails(
            "consensus_filter", env_extra={"STUB_BCFTOOLS_FAIL_SUB": "filter"}
        )
        self.assert_no_path("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz")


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
