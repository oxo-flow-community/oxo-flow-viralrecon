"""Executed branch tests and mutation self-tests for the 2027-01-01 audit
remediation (P1-1 bespoke reference staging, P2-1/P2-2 routing + dedup,
P2-3 barcode/guppyplex thresholds, P2-4 snpEff DB naming/GTF, P3-4
save_mpileup, P3-5 plain kraken2_db directory)."""

import gzip
import json
import os
import re
import subprocess
import unittest
from pathlib import Path

from rule_harness import RULES
from rule_test_base import RuleShellTestBase, PY


class AuditHelpers:
    def run_custom_shell(self, shell, env_extra=None, timeout=60):
        script = self.wd.root / "_custom_mutation.sh"
        script.write_text(shell)
        env = self.wd.env.copy()
        if env_extra:
            env.update({k: str(v) for k, v in env_extra.items()})
        return subprocess.run(
            ["bash", str(script)], cwd=self.wd.root, env=env,
            capture_output=True, text=True, timeout=timeout,
        )

    def mutate_shell(self, rule, old, new):
        shell, _, _, _ = self.wd.expand(rule)
        self.assertIn(old, shell, f"mutation anchor missing in {rule}: {old}")
        return shell.replace(old, new, 1)


class StageReferenceRulesTests(AuditHelpers, RuleShellTestBase):
    CUSTOM_FA = ">custom_chr\nTTTTGGGGCCCCAAAA\n"
    CUSTOM_GFF = "##gff-version 3\ncustom_chr\tx\tgene\t1\t15\t.\t+\t.\tID=g1\n"
    CUSTOM_GTF = (
        'custom_chr\tx\tgene\t1\t15\t.\t+\t.\tgene_id "g1"; gene_name "g1";\n')
    CUSTOM_BED = "custom_chr\t0\t8\tprimer1\t0\t+\n"

    def test_stage_fasta_copies_custom_reference_not_fixture(self):
        self.write("custom/myref.fa", self.CUSTOM_FA)
        # canonical path starts as the shipped fixture content
        self.assertNotEqual(self.wd.read("reference/genome.fa"), self.CUSTOM_FA)
        self.assert_run_ok("stage_fasta", config={"fasta": "custom/myref.fa"})
        self.assertEqual(self.wd.read("reference/genome.fa"), self.CUSTOM_FA)
        self.assertNotIn(">chr1", self.wd.read("reference/genome.fa"))

    def test_stage_gff_accepts_custom_gff_and_gtf(self):
        for path, content in (
            ("custom/annot.gff", self.CUSTOM_GFF),
            ("custom/annot.gtf", self.CUSTOM_GTF),
        ):
            self.write(path, content)
            self.assert_run_ok("stage_gff", config={"gff": path})
            self.assertEqual(self.wd.read("reference/genome.gff"), content)

    def test_stage_primer_bed_copies_custom_bed(self):
        self.write("custom/primers.bed", self.CUSTOM_BED)
        self.assert_run_ok("stage_primer_bed",
                           config={"primer_bed": "custom/primers.bed"})
        self.assertEqual(self.wd.read("reference/primers.bed"), self.CUSTOM_BED)

    def test_stage_rules_fail_closed_and_clear_stale(self):
        self.write("reference/genome.fa", "STALE_FASTA")
        self.write("reference/genome.gff", "STALE_GFF")
        self.write("reference/primers.bed", "STALE_BED")
        cases = [
            ("stage_fasta", {"fasta": "custom/missing.fa"}, "reference/genome.fa"),
            ("stage_gff", {"gff": "custom/missing.gff"}, "reference/genome.gff"),
            ("stage_primer_bed",
             {"primer_bed": "custom/missing.bed"}, "reference/primers.bed"),
        ]
        for rule, cfg, out in cases:
            self.assert_run_fails(rule, config=cfg)
            self.assert_no_path(out)
        self.write("custom/bad.fa", "not a fasta\n")
        self.write("custom/bad.gff", "too\tfew\tcolumns\n")
        self.write("custom/bad.bed", "chr1\tnotanint\t10\n")
        self.write("reference/genome.fa", "STALE")
        self.write("reference/genome.gff", "STALE")
        self.write("reference/primers.bed", "STALE")
        self.assert_run_fails("stage_fasta", config={"fasta": "custom/bad.fa"})
        self.assert_run_fails("stage_gff", config={"gff": "custom/bad.gff"})
        self.assert_run_fails("stage_primer_bed",
                              config={"primer_bed": "custom/bad.bed"})
        for out in ("reference/genome.fa", "reference/genome.gff",
                    "reference/primers.bed"):
            self.assert_no_path(out)

    def test_stage_fasta_mutation_copying_fixture_detected(self):
        self.write("custom/myref.fa", self.CUSTOM_FA)
        # Mutation: ignore the configured arg and always stage the fixture.
        shell, _, _, _ = self.wd.expand(
            "stage_fasta", config={"fasta": "custom/myref.fa"})
        mutated = shell.replace("custom/myref.fa",
                                "reference/fixtures/genome.fa")
        self.assertNotEqual(mutated, shell)
        proc = self.run_custom_shell(mutated)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotEqual(self.wd.read("reference/genome.fa"), self.CUSTOM_FA,
                            "fixture-copying mutation must not satisfy custom-ref test")

    def test_reference_wiring_guard_and_mutation(self):
        # No consumer may read the shipped fixture directly; canonical paths
        # must have a producer (stage_* or gunzip_*).
        def assert_no_fixture_inputs(rules):
            for name, rule in rules.items():
                inputs = rule.get("input", [])
                if isinstance(inputs, dict):
                    inputs = [inputs.get("path", "")]
                for item in inputs:
                    path = item.get("path", "") if isinstance(item, dict) else item
                    if "reference/fixtures/" in str(path):
                        raise AssertionError(
                            f"{name} reads shipped fixture path directly: {path}")

        produced = set()
        for name, rule in RULES.items():
            if name.startswith(("stage_", "gunzip_")):
                produced.update(rule.get("output", []))
        self.assertIn("reference/genome.fa", produced)
        self.assertIn("reference/genome.gff", produced)
        self.assertIn("reference/primers.bed", produced)
        assert_no_fixture_inputs(RULES)
        # Mutation: sending a consumer back to the fixture path must fail the
        # guard.
        mutated = {k: dict(v) for k, v in RULES.items()}
        mutated["prepare_genome"] = dict(mutated["prepare_genome"])
        mutated["prepare_genome"]["input"] = ["reference/fixtures/genome.fa"]
        with self.assertRaises(AssertionError):
            assert_no_fixture_inputs(mutated)
        # Default config still points at the shipped fixture sources.
        self.assertEqual(RULES["stage_fasta"]["input"], ["{config.fasta}"])


class MarkdupRoutingRulesTests(AuditHelpers, RuleShellTestBase):
    CONSUMERS = (
        "picard_metrics", "picard_metrics_wgs", "mosdepth_genome",
        "mosdepth_genome_wgs", "mosdepth_amplicon", "freyja_variants",
        "freyja_variants_wgs", "call_variants_ivar",
        "call_variants_bcftools", "call_variants_bcftools_wgs",
        "consensus_call", "consensus_call_wgs", "consensus_ivar",
        "consensus_ivar_wgs",
    )

    def _write_pair(self, bam_rel, bai_rel, content):
        self.write(bam_rel, content)
        self.write(bai_rel, content + "BAI")

    def test_pre_markdup_trimmed_and_untrimmed_route_distinct_inputs(self):
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "TRIMMED")
        self.write("variants/bowtie2/S1.ivar_trim.sorted.bam.bai", "TRIMMED_BAI")
        self.write("variants/bowtie2/S1.sorted.bam", "UNTRIMMED")
        self.write("variants/bowtie2/S1.sorted.bam.bai", "UNTRIMMED_BAI")
        self.assert_run_ok("route_pre_markdup_trimmed")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.pre_markdup.sorted.bam"),
            "TRIMMED")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.pre_markdup.sorted.bam.bai"),
            "TRIMMED_BAI")
        # Re-run the untrimmed router onto the same canonical outputs.
        self.assert_run_ok("route_pre_markdup_untrimmed")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.pre_markdup.sorted.bam"),
            "UNTRIMMED")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.pre_markdup.sorted.bam.bai"),
            "UNTRIMMED_BAI")

    def test_analysis_routes_marked_vs_plain(self):
        self.write("variants/bowtie2/S1.markduplicates.sorted.bam", "MARKED")
        self.write("variants/bowtie2/S1.markduplicates.sorted.bam.bai", "MARKED_BAI")
        self.write("variants/bowtie2/S1.pre_markdup.sorted.bam", "PLAIN")
        self.write("variants/bowtie2/S1.pre_markdup.sorted.bam.bai", "PLAIN_BAI")
        self.assert_run_ok("route_analysis_markdup")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.analysis.sorted.bam"), "MARKED")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.analysis.sorted.bam.bai"),
            "MARKED_BAI")
        self.assert_run_ok("route_analysis_plain")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.analysis.sorted.bam"), "PLAIN")
        self.assertEqual(
            self.wd.read("variants/bowtie2/S1.analysis.sorted.bam.bai"),
            "PLAIN_BAI")

    def test_route_failures_clear_stale_outputs(self):
        for rule, outs in (
            ("route_pre_markdup_trimmed",
             ("variants/bowtie2/S1.pre_markdup.sorted.bam",
              "variants/bowtie2/S1.pre_markdup.sorted.bam.bai")),
            ("route_pre_markdup_untrimmed",
             ("variants/bowtie2/S1.pre_markdup.sorted.bam",
              "variants/bowtie2/S1.pre_markdup.sorted.bam.bai")),
            ("route_analysis_markdup",
             ("variants/bowtie2/S1.analysis.sorted.bam",
              "variants/bowtie2/S1.analysis.sorted.bam.bai")),
            ("route_analysis_plain",
             ("variants/bowtie2/S1.analysis.sorted.bam",
              "variants/bowtie2/S1.analysis.sorted.bam.bai")),
        ):
            for out in outs:
                self.write(out, "STALE")
            self.assert_run_fails(rule)
            for out in outs:
                self.assert_no_path(out)

    def test_skip_ivar_trim_and_dedup_gate_wiring(self):
        # P2-1: skip_ivar_trim reroutes to untrimmed sorted BAM; no consumer
        # reads ivar_trim directly.
        self.assertIn("!config.skip_ivar_trim",
                      RULES["route_pre_markdup_trimmed"]["when"])
        self.assertIn("(config.skip_ivar_trim || config.protocol != 'amplicon')",
                      RULES["route_pre_markdup_untrimmed"]["when"])
        for name in self.CONSUMERS:
            inputs = " ".join(
                i.get("path", "") if isinstance(i, dict) else i
                for i in RULES[name].get("input", []))
            self.assertIn("analysis.sorted.bam", inputs, name)
            self.assertNotIn("ivar_trim.sorted.bam", inputs, name)
        # P2-2: MarkDuplicates feeds route_analysis_markdup; plain route is
        # only selected when skip_markduplicates is true.
        self.assertIn("!config.skip_markduplicates",
                      RULES["route_analysis_markdup"]["when"])
        self.assertIn("config.skip_markduplicates",
                      RULES["route_analysis_plain"]["when"])
        self.assertIn("pre_markdup.sorted.bam",
                      " ".join(RULES["markduplicates"]["input"]))
        self.assertIn("pre_markdup.sorted.bam",
                      " ".join(RULES["markduplicates_wgs"]["input"]))

    def test_routing_wiring_mutations_detected(self):
        def assert_routing_wiring(rules):
            for name in self.CONSUMERS:
                inputs = " ".join(
                    i.get("path", "") if isinstance(i, dict) else i
                    for i in rules[name].get("input", []))
                if "ivar_trim.sorted.bam" in inputs:
                    raise AssertionError(f"{name} reverted to trimmed BAM")
                if "analysis.sorted.bam" not in inputs:
                    raise AssertionError(f"{name} does not consume analysis BAM")
            for name in ("markduplicates", "markduplicates_wgs"):
                inputs = " ".join(
                    i.get("path", "") if isinstance(i, dict) else i
                    for i in rules[name].get("input", []))
                if "pre_markdup.sorted.bam" not in inputs:
                    raise AssertionError(
                        f"{name} does not consume pre_markdup sorted BAM")

        assert_routing_wiring(RULES)
        # Revert P2-1 consumer input and verify the guard fails.
        mutated = {k: dict(v) for k, v in RULES.items()}
        mutated["call_variants_ivar"] = dict(mutated["call_variants_ivar"])
        mutated["call_variants_ivar"]["input"] = [
            "variants/bowtie2/{sample}.ivar_trim.sorted.bam",
            "reference/genome.fa", "reference/genome.gff"]
        with self.assertRaises(AssertionError):
            assert_routing_wiring(mutated)
        # Revert P2-2 MarkDuplicates input and verify the wiring guard fails.
        bad_markdup = {k: dict(v) for k, v in RULES.items()}
        bad_markdup["markduplicates"] = dict(bad_markdup["markduplicates"])
        bad_markdup["markduplicates"]["input"] = [
            "variants/bowtie2/{sample}.ivar_trim.sorted.bam",
            "reference/genome.fa"]
        with self.assertRaises(AssertionError):
            assert_routing_wiring(bad_markdup)


class BarcodeThresholdRulesTests(AuditHelpers, RuleShellTestBase):
    def _fastq(self, rel, n_reads):
        lines = []
        for i in range(n_reads):
            lines.append(f"@r{i}\nACGT\n+\nIIII\n")
        self.write_gz(rel, "".join(lines))

    def test_barcode_read_count_exact_numeric(self):
        self._fastq("custom/barcode1/a.fastq.gz", 7)
        self._fastq("custom/barcode1/b.fastq.gz", 3)
        self.assert_run_ok(
            "barcode_read_count",
            input_override={0: "custom/barcode1"})
        self.assertEqual(self.wd.read("qc/barcode_reads/S1.count.txt"), "10\n")

    def test_barcode_read_count_failures_clear_stale(self):
        self.write("qc/barcode_reads/S1.count.txt", "STALE")
        self.assert_run_fails(
            "barcode_read_count",
            input_override={0: "custom/missing"})
        self.assert_no_path("qc/barcode_reads/S1.count.txt")
        # corrupt gzip
        p = self.wd.root / "custom/barcode1/x.fastq.gz"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"not gzip")
        self.assert_run_fails(
            "barcode_read_count",
            input_override={0: "custom/barcode1"})
        self.assert_no_path("qc/barcode_reads/S1.count.txt")
        # non-multiple-of-4 FASTQ line count
        p.unlink()
        self.write_gz("custom/barcode1/x.fastq.gz",
                      "@r1\nACGT\n+\n")
        self.assert_run_fails(
            "barcode_read_count",
            input_override={0: "custom/barcode1"})
        self.assert_no_path("qc/barcode_reads/S1.count.txt")

    def test_guppyplex_qc_threshold_boundaries(self):
        # S1=9 fails (<10), S2=10 passes (==10), S3=11 passes (>10),
        # S4 missing output is skipped.
        self._fastq("fastq/S1.fastq.gz", 9)
        self._fastq("fastq/S2.fastq.gz", 10)
        self._fastq("fastq/S3.fastq.gz", 11)
        proc = self.assert_run_ok(
            "guppyplex_qc",
            config={"samples_list": "S1,S2,S3,S4",
                    "min_guppyplex_reads": 10})[0]
        out = self.wd.read("qc/fail_guppyplex_count_samples_mqc.tsv")
        self.assertEqual(out, "Sample\tRead count\nS1\t9\n")
        self.assertNotIn("S2", out)
        self.assertNotIn("S3", out)

    def test_guppyplex_qc_mutation_le_boundary_detected(self):
        self._fastq("fastq/S2.fastq.gz", 10)
        shell, _, _, _ = self.wd.expand(
            "guppyplex_qc",
            config={"samples_list": "S2", "min_guppyplex_reads": 10})
        mutated = shell.replace("-lt 10", "-le 10", 1)
        self.assertIn("-le 10", mutated)
        proc = self.run_custom_shell(mutated)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out = self.wd.read("qc/fail_guppyplex_count_samples_mqc.tsv")
        self.assertIn("S2\t10", out, "<= mutation should wrongly fail S2")

    def test_guppyplex_qc_failures_clear_stale(self):
        self.write("qc/fail_guppyplex_count_samples_mqc.tsv", "STALE")
        p = self.wd.root / "fastq/S1.fastq.gz"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"corrupt")
        self.assert_run_fails(
            "guppyplex_qc",
            config={"samples_list": "S1", "min_guppyplex_reads": 10})
        self.assert_no_path("qc/fail_guppyplex_count_samples_mqc.tsv")

    def test_barcode_and_guppyplex_gate_atoms_present(self):
        when = RULES["artic_guppyplex"]["when"]
        self.assertIn("regex_extract('qc/barcode_reads/{sample}.count.txt'",
                      when)
        self.assertIn("> config.min_barcode_reads", when)
        self.assertIn("config.platform == 'nanopore'", when)
        # The engine does not infer an edge from regex_extract(); the producer
        # must be an explicit dependency or the gate can evaluate before the
        # count file exists on a clean tree.
        self.assertIn("barcode_read_count",
                      RULES["artic_guppyplex"].get("depends_on", []))
        self.assertEqual(RULES["guppyplex_qc"]["output"],
                         ["qc/fail_guppyplex_count_samples_mqc.tsv"])
        self.assertNotIn("fail_guppyplex_count_samples_mqc.tsv",
                         RULES["barcode_qc_manifest"]["output"])


SNPEFF_BUILD_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
cwd = os.getcwd()
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": cwd}) + "\n")
if os.environ.get("STUB_SNPEFF_BUILD_FAIL") == "1":
    sys.exit(1)
data_dir = args[args.index("-dataDir") + 1]
db_name = args[-1]
genome_dir = os.path.join(data_dir, db_name)
os.makedirs(genome_dir, exist_ok=True)
# Reject a GTF build invoked with -gff3 (the old port bug) or GFF with -gtf22.
if os.path.exists(os.path.join(genome_dir, "genes.gtf")) and "-gtf22" not in args:
    print("GTF input built without -gtf22", file=sys.stderr)
    sys.exit(5)
if os.path.exists(os.path.join(genome_dir, "genes.gff")) and "-gtf22" in args:
    print("GFF input built with -gtf22", file=sys.stderr)
    sys.exit(6)
open(os.path.join(genome_dir, "snpEffectPredictor.bin"), "w").write("PREDICTOR")
"""


class BuildSnpeffDbTests(AuditHelpers, RuleShellTestBase):
    GFF3 = "##gff-version 3\ncustom_chr\tx\tgene\t1\t15\t.\t+\t.\tID=g1\n"
    GTF = ('custom_chr\tx\tgene\t1\t15\t.\t+\t.\tgene_id "g1"; gene_name "g1";\n')
    FASTA = ">custom_chr\nTTTTGGGGCCCCAAAA\n"

    def _setup(self):
        self.py_stub("snpEff", SNPEFF_BUILD_STUB)
        self.write("custom/myref.fa", self.FASTA)
        self.write("custom/annot.gff3", self.GFF3)
        self.write("custom/annot.gtf", self.GTF)
        self.write("reference/genome.fa", self.FASTA)
        self.write("reference/genome.gff", self.GFF3)
        self.args_log = self.wd.root / "build_args.log"
        return {"STUB_ARGS_LOG": str(self.args_log)}

    def _calls(self):
        return [json.loads(line) for line in self.args_log.read_text().splitlines()]

    def test_gff3_custom_basename_db(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db",
            config={"fasta": "custom/myref.fa", "gff": "custom/annot.gff3"},
            env_extra=env)
        call = self._calls()[0]
        self.assertIn("-gff3", call["args"])
        self.assertNotIn("-gtf22", call["args"])
        self.assertEqual(call["args"][-1], "myref")
        db = self.wd.root / "reference/snpeff_db"
        self.assertTrue((db / "myref/snpEffectPredictor.bin").is_file())
        self.assertTrue((db / "myref/genes.gff3").is_symlink())
        self.assertTrue((db / "genomes/myref.fa").is_symlink())
        self.assertEqual(
            self.wd.read("reference/snpeff.config").strip(),
            "myref.genome : myref")
        self.assertFalse((db / "genome").exists())

    def test_gtf_custom_basename_db_uses_gtf22(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db",
            config={"fasta": "custom/myref.fa", "gff": "custom/annot.gtf"},
            env_extra=env)
        call = self._calls()[0]
        self.assertIn("-gtf22", call["args"])
        self.assertNotIn("-gff3", call["args"])
        self.assertEqual(call["args"][-1], "myref")
        db = self.wd.root / "reference/snpeff_db"
        self.assertTrue((db / "myref/snpEffectPredictor.bin").is_file())
        self.assertTrue((db / "myref/genes.gtf").is_symlink())
        self.assertFalse((db / "myref/genes.gff").exists())
        self.assertEqual(
            self.wd.read("reference/snpeff.config").strip(),
            "myref.genome : myref")

    def test_gff_extension_kept_for_gff_input(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db",
            config={"fasta": "custom/myref.fa", "gff": "custom/annot.gff3"},
            env_extra=env)
        self.assertTrue((self.wd.root /
                         "reference/snpeff_db/myref/genes.gff3").is_symlink())

    def test_missing_extension_fails_closed(self):
        env = self._setup()
        self.assert_run_fails(
            "build_snpeff_db",
            config={"fasta": "custom/noext", "gff": "custom/annot.gff3"},
            env_extra=env)
        self.assertFalse(self.args_log.exists())
        self.assert_no_path("reference/snpeff_db")
        self.assert_no_path("reference/snpeff.config")

    def test_gtf_mutation_gff3_flag_detected_by_stub(self):
        env = self._setup()
        shell, _, _, _ = self.wd.expand(
            "build_snpeff_db",
            config={"fasta": "custom/myref.fa", "gff": "custom/annot.gtf"})
        mutated = shell.replace('build_flag="-gtf22"', 'build_flag="-gff3"', 1)
        self.assertNotEqual(mutated, shell)
        proc = self.run_custom_shell(mutated, env_extra=env)
        self.assertNotEqual(proc.returncode, 0,
                            "gtf input with -gff3 mutation unexpectedly succeeded")
        self.assertIn("GTF input built without -gtf22", proc.stderr)

    def test_snpeff_ann_uses_db_name_from_config(self):
        self.py_stub("snpEff", SNPEFF_OP_STUB)
        self.py_stub("bgzip", BGZIP_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.py_stub("bcftools", BCFTOOLS_STATS_STUB)
        self.write("variants/ivar/S1.sorted.vcf.gz", "")
        with gzip.open(self.wd.root / "variants/ivar/S1.sorted.vcf.gz", "wt") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "chr1\t10\t.\tA\tT\t.\tPASS\t.\n")
        self.write("reference/genome.fa", self.FASTA)
        (self.wd.root / "reference/snpeff_db/custom_ref").mkdir(parents=True,
                                                                 exist_ok=True)
        self.write("reference/snpeff.config", "custom_ref.genome : custom_ref\n")
        log = self.wd.root / "snpeff_ann.log"
        self.assert_run_ok("snpeff_ann", env_extra={"STUB_ARGS_LOG": str(log)})
        calls = [json.loads(line) for line in log.read_text().splitlines()]
        call = calls[0]
        self.assertEqual(call["args"][1], "custom_ref", call)
        self.assertIn("custom_ref", call["args"])
        self.assertNotIn("genome", call["args"])


SNPEFF_OP_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
csv_out = args[args.index("-csvStats") + 1]
open(csv_out, "w").write("report\n")
open("snpEff_summary.html", "w").write("<html><table>snpEff summary</table></html>")
sys.stdout.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr1\t10\t.\tA\tT\t.\tPASS\tANN=T|missense_variant|||||||MODERATE|G\n")
"""

BGZIP_STUB = r"""
import gzip, sys
args = sys.argv[1:]
path = [a for a in args if not a.startswith("-") and a != "-@" and
        not a.isdigit()][-1]
data = gzip.decompress(open(path, "rb").read()) if path.endswith(".gz") else open(path, "rb").read()
sys.stdout.buffer.write(gzip.compress(data))
"""

TABIX_STUB = r"""
import sys
args = sys.argv[1:]
path = [a for a in args if not a.startswith("-") and not a.isdigit()][-1]
open(path + ".tbi", "w").write("TBI")
"""

BCFTOOLS_STATS_STUB = r"""
import sys
print("SN\t0\tnumber of records:\t1")
"""


class SaveMpileupTests(AuditHelpers, RuleShellTestBase):
    SAMTOOLS_MPILEUP_STUB = r"""
import os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_MPILEUP_EMPTY") == "1":
    sys.exit(0)
print("chr1\t10\tA\t1\t.\tI")
"""
    BCFTOOLS_MPILEUP_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(" ".join(args) + "\n")
if os.environ.get("STUB_MPILEUP_EMPTY") == "1":
    sys.exit(0)
print("chr1\t10\tA\t1\t.\tI")
"""

    BGZIP_STUB = r"""
import gzip, sys
data = sys.stdin.buffer.read()
sys.stdout.buffer.write(gzip.compress(data))
"""

    def _setup(self):
        self.py_stub("samtools", self.SAMTOOLS_MPILEUP_STUB)
        self.py_stub("bcftools", self.BCFTOOLS_MPILEUP_STUB)
        self.py_stub("bgzip", self.BGZIP_STUB)
        self.write("variants/bowtie2/S1.analysis.sorted.bam", "BAM")
        self.write("reference/genome.fa", ">chr1\nACGTACGTACGT\n")
        return {"STUB_ARGS_LOG": str(self.wd.root / "mpileup.log")}

    def test_save_mpileup_ivar_success_and_args(self):
        env = self._setup()
        self.assert_run_ok("save_mpileup_ivar", env_extra=env)
        out = self.wd.read("variants/ivar/S1.mpileup")
        self.assertTrue(out.startswith("chr1\t10\tA\t1"))
        self.assertEqual(out.count("\n"), 1)
        args = (self.wd.root / "mpileup.log").read_text()
        self.assertIn("mpileup --ignore-overlaps --count-orphans --no-BAQ",
                      args)
        self.assertIn("--reference reference/genome.fa", args)
        self.assertIn("variants/bowtie2/S1.analysis.sorted.bam", args)

    def test_save_mpileup_ivar_failure_clears_stale(self):
        env = self._setup()
        env["STUB_MPILEUP_EMPTY"] = "1"
        self.write("variants/ivar/S1.mpileup", "STALE")
        self.assert_run_fails("save_mpileup_ivar", env_extra=env)
        self.assert_no_path("variants/ivar/S1.mpileup")

    def test_save_mpileup_bcftools_success_and_args(self):
        env = self._setup()
        self.assert_run_ok("save_mpileup_bcftools", env_extra=env)
        out = self.wd.root / "variants/bcftools/S1.orig.mpileup.gz"
        self.assertTrue(out.is_file())
        with gzip.open(out, "rt") as fh:
            text = fh.read()
        self.assertTrue(text.startswith("chr1\t10\tA\t1"))
        args = (self.wd.root / "mpileup.log").read_text()
        self.assertIn("mpileup --fasta-ref reference/genome.fa", args)
        self.assertIn("--annotate FORMAT/AD", args)
        self.assertIn("variants/bowtie2/S1.analysis.sorted.bam", args)

    def test_save_mpileup_bcftools_failure_clears_stale(self):
        env = self._setup()
        env["STUB_MPILEUP_EMPTY"] = "1"
        self.write("variants/bcftools/S1.orig.mpileup.gz", "STALE")
        self.assert_run_fails("save_mpileup_bcftools", env_extra=env)
        self.assert_no_path("variants/bcftools/S1.orig.mpileup.gz")

    def test_callers_do_not_declare_or_placeholder_mpileup(self):
        for name in ("call_variants_ivar", "call_variants_bcftools",
                     "call_variants_bcftools_wgs"):
            outs = " ".join(RULES[name]["output"])
            self.assertNotIn("mpileup", outs, name)
            self.assertNotIn(": > ", RULES[name]["shell"])
        self.assertIn("save_mpileup", RULES["save_mpileup_ivar"]["when"])
        self.assertIn("save_mpileup", RULES["save_mpileup_bcftools"]["when"])
        self.assertIn("variant_caller == 'ivar'",
                      RULES["save_mpileup_ivar"]["when"])
        self.assertIn("variant_caller == 'bcftools'",
                      RULES["save_mpileup_bcftools"]["when"])
        self.assertIn("protocol == 'metagenomic'",
                      RULES["save_mpileup_bcftools"]["when"])


class PlainKraken2DirTests(AuditHelpers, RuleShellTestBase):
    def test_plain_directory_is_linked_and_validated(self):
        self.write("reference/plain_k2/hash.k2d", "HASH\n")
        self.write("reference/plain_k2/taxo.k2d", "TAXO\n")
        self.assert_run_ok("untar_kraken2_db",
                           config={"kraken2_db": "reference/plain_k2"})
        out = self.wd.root / "reference/kraken2_db"
        self.assertTrue(out.is_symlink(), "plain dir should be symlinked")
        self.assertEqual((out / "hash.k2d").read_text(), "HASH\n")
        self.assertEqual((out / "taxo.k2d").read_text(), "TAXO\n")

    def test_missing_or_inside_output_fails_closed(self):
        self.assert_run_fails("untar_kraken2_db",
                              config={"kraken2_db": "reference/nope"})
        self.assert_no_path("reference/kraken2_db")
        self.write("reference/kraken2_db/hash.k2d", "OLD")
        self.assert_run_fails(
            "untar_kraken2_db",
            config={"kraken2_db": "reference/kraken2_db"})
        self.assertEqual(
            self.wd.read("reference/kraken2_db/hash.k2d"), "OLD")


class StaticResourceAndOutputGuards(unittest.TestCase):
    def test_upstream_resource_alignment(self):
        expected = {
            "pycoqc": (6, "36G", "8h"),
            "artic_guppyplex": (12, "72G", "16h"),
            "kraken2_nanopore": (12, "72G", "16h"),
            "freyja_boot": (12, "72G", "16h"),
            "freyja_boot_updated": (12, "72G", "16h"),
            "freyja_demix": (2, "12G", "4h"),
            "freyja_demix_updated": (2, "12G", "4h"),
            "plot_mosdepth_genome": (6, "36G", "8h"),
            "plot_mosdepth_amplicon": (6, "36G", "8h"),
        }
        for rule, (threads, mem, time) in expected.items():
            res = RULES[rule]["resources"]
            self.assertEqual(
                (int(res["threads"]), res["memory"], res["time_limit"]),
                (threads, mem, time), rule)

    def test_illumina_mosdepth_upstream_names_and_no_sentinels(self):
        for rule in ("mosdepth_genome", "mosdepth_genome_wgs",
                     "mosdepth_amplicon"):
            outs = RULES[rule]["output"]
            self.assertIn("variants/bowtie2/mosdepth/_work/", outs[0])
            for suffix in ("{sample}.mosdepth.summary.txt",
                           "{sample}.mosdepth.global.dist.txt",
                           "{sample}.per-base.bed.gz",
                           "{sample}.regions.bed.gz"):
                self.assertTrue(any(o.endswith(suffix) for o in outs),
                                (rule, suffix, outs))
        for rule in ("plot_mosdepth_genome", "plot_mosdepth_amplicon"):
            shell = RULES[rule]["shell"]
            self.assertIn("--output_suffix mosdepth", shell)
            self.assertIn("--input_suffix .regions.bed.gz", shell)
            self.assertNotIn("sample\tnote", shell)
            self.assertNotIn("%PDF-1.4", shell)
            self.assertIn(".mosdepth.summary.txt", shell)
            self.assertNotIn("NO_INPUTS.txt", shell)

    def test_freyja_boot_upstream_names_and_pdfs_declared(self):
        outs = RULES["freyja_boot"]["output"]
        self.assertEqual(outs, [
            "variants/freyja/bootstrap/{sample}_lineages.csv",
            "variants/freyja/bootstrap/{sample}_summarized.csv",
            "variants/freyja/bootstrap/{sample}_lineages.pdf",
            "variants/freyja/bootstrap/{sample}_summarized.pdf",
        ])
        shell = RULES["freyja_boot"]["shell"]
        self.assertIn("--boxplot pdf", shell)
        self.assertNotIn("upstream drops such samples", shell)
        self.assertIn("exit 1", shell)
        for rule in ("freyja_demix", "freyja_boot",
                     "freyja_demix_updated", "freyja_boot_updated"):
            body = RULES[rule]["shell"]
            self.assertIn("n_rows", body, rule)
            self.assertIn("no usable variant rows", body, rule)
            self.assertIn("exit 1", body, rule)
            # PASS is not the Freyja input predicate: iVar emits PASS=FALSE for
            # non-significant rows and Freyja uses ALT_FREQ of every row.
            self.assertNotIn('$14 == "TRUE"', body, rule)
            self.assertNotIn("n_pass", body, rule)
            self.assertIn("ignores the iVar PASS column", body, rule)
            if "updated" not in rule:
                self.assertIn("n_match", body, rule)
                self.assertIn("no variant matches a barcode mutation", body, rule)

    def test_freyja_fixtures_use_real_usher_schema(self):
        import csv
        refs = Path(__file__).resolve().parent / "fixtures" / "refs"
        with open(refs / "freyja_barcodes.csv", newline="") as fh:
            rows = list(csv.reader(fh))
        self.assertGreaterEqual(len(rows), 2)
        header = rows[0]
        self.assertEqual(header[0], "")
        mutations = header[1:]
        self.assertGreater(len(mutations), 0)
        for mut in mutations:
            self.assertRegex(mut, r"^[ACGT][0-9]+[ACGT]$")
        for row in rows[1:]:
            self.assertEqual(len(row), len(header))
            self.assertNotEqual(row[0], "")
            for value in row[1:]:
                self.assertIn(float(value), (0.0, 1.0))
        meta = json.loads((refs / "freyja_lineages.json").read_text())
        self.assertIsInstance(meta, list)
        known = {entry["name"] for entry in meta}
        for entry in meta:
            known.update(entry.get("pango_descendants", []))
        for row in rows[1:]:
            self.assertIn(row[0], known)

    def test_multiqc_inputs_exclude_nanopore_sentinel_artifacts(self):
        # Retained nanopore plot sentinels are clearly non-data markers; the
        # MultiQC rules consume only explicit named result files, never
        # NO_INPUTS.txt or the heatmap sentinel TSV/PDF.
        for rule in ("multiqc", "multiqc_nanopore"):
            spec = RULES[rule]
            patterns = [entry["pattern"] for entry in spec.get("expand_inputs", [])]
            self.assertTrue(patterns, rule)
            for pat in patterns:
                self.assertNotIn("NO_INPUTS", pat, (rule, pat))
                self.assertNotIn(".heatmap.", pat, (rule, pat))
            self.assertIn("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
                          patterns, rule)
            shell = spec["shell"]
            self.assertNotIn("NO_INPUTS.txt", shell, rule)
            self.assertNotIn(".heatmap.tsv", shell, rule)
            self.assertNotIn(".heatmap.pdf", shell, rule)
        # Header-only matrix sentinel carries only the 'sample' column; any
        # consumer that requires data rows sees zero samples.
        np_shell = RULES["plot_mosdepth_amplicon_nanopore"]["shell"]
        self.assertIn("printf 'sample", np_shell)
        self.assertIn("> \"$mqc\"", np_shell)
        self.assertIn("NO_INPUTS.txt", RULES["plot_mosdepth_genome_nanopore"]["shell"])
        self.assertIn("NO_INPUTS.txt", np_shell)
        # Header-only long-table placeholders and quast zero-input sentinel
        # remain explicitly documented in README.
        readme = (Path(__file__).resolve().parent.parent / "README.md").read_text()
        for needle in ("NO_INPUTS.txt", "header-only `SAMPLE` CSV",
                       "header-only `Assembly`", "placeholder scaffolds"):
            self.assertIn(needle, readme, needle)


if __name__ == "__main__":
    unittest.main()
