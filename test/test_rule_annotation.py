"""Executed shell tests for variants_long_table* and additional_annotation."""

import csv
import gzip
import json
import os

from rule_test_base import RuleShellTestBase, PY


QUERY_BCFTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_BCFTOOLS_FAIL_QUERY") == "1":
    sys.exit(1)
if args and args[0] == "query":
    vcf = args[-1]
    sample = os.path.basename(vcf).replace(".sorted.vcf.gz", "")
    mode = os.environ.get("STUB_QUERY_MODE", "nonzero")
    zero_samples = set(filter(None, os.environ.get("STUB_ZERO_SAMPLES", "").split(",")))
    bcftools_mode = os.environ.get("STUB_BCFTOOLS_MODE") == "1"
    if mode == "zero" or sample in zero_samples:
        if bcftools_mode:
            print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD")
        else:
            print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP")
        sys.exit(0)
    if bcftools_mode:
        print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD")
        if sample == "S2":
            print("custom_contig\t101\tC\tG\tPASS\t99\t65,34")
        else:
            print("custom_contig\t100\tA\tT\tPASS\t100\t0,40")
    else:
        print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP")
        if sample == "S2":
            print("custom_contig\t101\tC\tG\tPASS\t99\t65\t34")
        else:
            print("custom_contig\t100\tA\tT\tPASS\t100\t60\t40")
    sys.exit(0)
sys.exit(2)
"""

SNPEFF_ANN_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"cmd": "snpEff", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SNPEFF_FAIL") == "1":
    sys.exit(1)
csv_path = args[args.index("-csvStats") + 1]
with open(csv_path, "w") as fh:
    fh.write("# snpEff csv\n")
print("##fileformat=VCFv4.2")
print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
print("custom_contig\t100\t.\tA\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|gene1")
"""

SNPSIFT_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"cmd": "SnpSift", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SNPSIFT_FAIL") == "1":
    sys.exit(1)
vcf = args[args.index("-e") + 2]
sample = os.path.basename(vcf).split(".")[0]
print("CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tHGVS_C\tHGVS_P")
if sample == "S2":
    print("custom_contig\t101\tC\tG\tgene2\tmissense_variant\tc.2C>G\tp.Pro6Gly")
else:
    print("custom_contig\t100\tA\tT\tgene1\tmissense_variant\tc.1A>T\tp.Lys5Ile")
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
if not paths:
    sys.exit(2)
with open(paths[0], "rb") as fh:
    data = fh.read()
sys.stdout.buffer.write(gzip.compress(data))
"""

TABIX_STUB = r"""
import os, sys
args = sys.argv[1:]
paths = [a for a in args if not a.startswith("-") and a not in ("vcf", "vcf.gz")]
p = paths[-1]
if not os.path.exists(p):
    sys.exit(1)
open(p + ".tbi", "w").write("TBI")
"""

QUERY_ADDITIONAL_STUB = r"""
import os, sys
args = sys.argv[1:]
if args and args[0] == "query":
    vcf = args[-1]
    sample = os.path.basename(vcf).replace(".sorted.vcf.gz", "")
    mode = os.environ.get("STUB_QUERY_MODE", "nonzero")
    zero_samples = set(filter(None, os.environ.get("STUB_ZERO_SAMPLES", "").split(",")))
    np_mode = os.environ.get("STUB_NANOPORE_MODE") == "1"
    if mode == "zero" or sample in zero_samples:
        if np_mode:
            print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD")
        else:
            print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP")
        sys.exit(0)
    if np_mode:
        print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD")
        print("custom_contig\t100\tA\tT\tPASS\t100\t60,40")
    else:
        print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP")
        if sample == "S2":
            print("custom_contig\t101\tC\tG\tPASS\t99\t65\t34")
        else:
            print("custom_contig\t100\tA\tT\tPASS\t100\t60\t40")
    sys.exit(0)
sys.exit(2)
"""


class LongTableTests(RuleShellTestBase):
    def _setup(self):
        self.py_stub("bcftools", QUERY_BCFTOOLS_STUB)
        for sample, pos, ref, alt in (("S1", 100, "A", "T"), ("S2", 101, "C", "G")):
            self.write(f"variants/ivar/{sample}.sorted.vcf.gz", "VCF")
            self.write(
                f"variants/ivar/snpeff/{sample}.snpsift.txt",
                "CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tHGVS_C\tHGVS_P\n"
                f"custom_contig\t{pos}\t{ref}\t{alt}\tgene{sample[1]}\t"
                "missense_variant\tc.1A>T\tp.Lys5Ile\n",
            )
            self.write(
                f"variants/ivar/consensus/bcftools/pangolin/{sample}.pangolin.csv",
                f"taxon,lineage\n{sample},B.{sample[1]}\n",
            )
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        return {"TMPDIR": str(self.tmpdir)}

    def _rows(self, path):
        with open(path, newline="", encoding="utf-8-sig") as fh:
            return list(csv.DictReader(fh))

    def test_ivar_long_table_numeric_and_stale_isolation(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok("variants_long_table", env_extra=env)
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertAlmostEqual(float(rows[1]["AF"]), 0.34)
        self.assertEqual(rows[0]["CALLER"], "ivar")
        self.assertEqual(rows[0]["LINEAGE"], "B.1")
        self.assertEqual(rows[0]["GENE"], "gene1")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

        # rerun with only S1 in the cohort while legacy fixed staging dirs
        # still hold S2 (and a stale unrelated sample): output must be S1-only
        self.write("bcftools_query/S2.bcftools_query.txt", "stale")
        self.write("snpsift/S2.snpsift.txt", "stale")
        self.write("pangolin/S2.pangolin.csv", "stale")
        proc, _, outputs = self.assert_run_ok(
            "variants_long_table",
            input_override={
                0: ["variants/ivar/S1.sorted.vcf.gz"],
                1: ["variants/ivar/snpeff/S1.snpsift.txt"],
                2: ["variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"],
            },
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1"])
        self.assert_no_path("bcftools_query")
        self.assert_no_path("snpsift")
        self.assert_no_path("pangolin")

    def test_bcftools_long_table_numeric(self):
        env = self._setup()
        env["STUB_BCFTOOLS_MODE"] = "1"
        proc, _, outputs = self.assert_run_ok(
            "variants_long_table_bcftools", env_extra=env
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertAlmostEqual(float(rows[1]["AF"]), 0.34)
        self.assertEqual(rows[0]["CALLER"], "bcftools")

    def test_zero_variant_placeholder_without_python(self):
        env = self._setup()
        env["STUB_QUERY_MODE"] = "zero"
        self.wd.root.joinpath("variants/ivar/snpeff").rename(self.wd.root / "snpsift_off")
        # failing python proves the verified zero-variant path never calls it
        self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(1)\n")
        proc, _, outputs = self.assert_run_ok(
            "variants_long_table",
            input_override={1: []},
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_python_partial_output_failure_and_silent_no_output(self):
        env = self._setup()
        self.write("variants/ivar/variants_long_table.csv", "STALE")
        self.wd.set_python(
            f"""#!{PY}
import sys
out = sys.argv[sys.argv.index("--output_file") + 1]
open(out, "w").write("PARTIAL")
sys.exit(1)
"""
        )
        self.assert_run_fails("variants_long_table", env_extra=env)
        self.assert_no_path("variants/ivar/variants_long_table.csv")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

        # exits 0 without writing output while query tables have rows -> fail
        self._setup()
        self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(0)\n")
        self.assert_run_fails("variants_long_table", env_extra=env)
        self.assert_no_path("variants/ivar/variants_long_table.csv")

    def test_query_failure_is_not_masked(self):
        env = self._setup()
        env["STUB_BCFTOOLS_FAIL_QUERY"] = "1"
        self.write("variants/ivar/variants_long_table.csv", "STALE")
        self.assert_run_fails("variants_long_table", env_extra=env)
        self.assert_no_path("variants/ivar/variants_long_table.csv")

    def test_zero_variant_unmatched_literal_globs(self):
        # Only the VCF glob matches; snpsift/pangolin patterns stay literal
        # unmatched words exactly as the engine supplies them.
        env = self._setup()
        env["STUB_QUERY_MODE"] = "zero"
        for rel in (
            "variants/ivar/snpeff/S1.snpsift.txt",
            "variants/ivar/snpeff/S2.snpsift.txt",
            "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv",
            "variants/ivar/consensus/bcftools/pangolin/S2.pangolin.csv",
        ):
            (self.wd.root / rel).unlink()
        self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(1)\n")
        proc, _, outputs = self.assert_run_ok("variants_long_table", env_extra=env)
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_mixed_cohort_zero_variant_sample_pruned(self):
        env = self._setup()
        env["STUB_ZERO_SAMPLES"] = "S2"
        # producers for the zero-variant sample are skipped upstream
        (self.wd.root / "variants/ivar/snpeff/S2.snpsift.txt").unlink()
        (self.wd.root / "variants/ivar/consensus/bcftools/pangolin/S2.pangolin.csv").unlink()
        proc, _, outputs = self.assert_run_ok("variants_long_table", env_extra=env)
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1"])
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_skip_pangolin_unmatched_glob_keeps_rows(self):
        env = self._setup()
        self.wd.root.joinpath("variants/ivar/consensus/bcftools/pangolin").rename(
            self.wd.root / "pangolin_off"
        )
        proc, _, outputs = self.assert_run_ok("variants_long_table", env_extra=env)
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertNotIn("LINEAGE", rows[0])
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_zero_input_creates_output_dir(self):
        env = self._setup()
        import shutil
        shutil.rmtree(self.wd.root / "variants/ivar")
        proc, _, outputs = self.assert_run_ok(
            "variants_long_table",
            input_override={0: [], 1: [], 2: []},
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertTrue((self.wd.root / "variants/ivar").is_dir())

    def test_missing_explicit_input_still_fails(self):
        env = self._setup()
        self.assert_run_fails(
            "variants_long_table",
            input_override={0: ["variants/ivar/MISSING.sorted.vcf.gz"]},
            env_extra=env,
        )

    def _run_both_long_tables(self, config=None):
        results = []
        for rule, bcftools_mode in (
            ("variants_long_table", False),
            ("variants_long_table_bcftools", True),
        ):
            env = self._setup()
            if bcftools_mode:
                env["STUB_BCFTOOLS_MODE"] = "1"
            proc, _, outputs = self.assert_run_ok(
                rule, config=config, env_extra=env
            )
            results.append((rule, env, outputs))
        return results

    def test_stale_per_sample_files_filtered_by_selected_samples(self):
        # _setup writes S1 and S2 VCF/SnpSift/Pangolin in the real dirs.
        for rule, env, outputs in self._run_both_long_tables(
            config={"samples_list": "S1"}
        ):
            rows = self._rows(self.wd.root / outputs[0])
            self.assertEqual([r["SAMPLE"] for r in rows], ["S1"], rule)
            # stale non-selected files are ignored, not destructively deleted
            self.assertTrue(
                self.wd.exists("variants/ivar/S2.sorted.vcf.gz"), rule
            )

    def test_stale_pangolin_excluded_when_skip_pangolin(self):
        for rule, env, outputs in self._run_both_long_tables(
            config={"skip_pangolin": True}
        ):
            rows = self._rows(self.wd.root / outputs[0])
            self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"], rule)
            self.assertNotIn("LINEAGE", rows[0], rule)
            # stale Pangolin files were present and left untouched on disk
            self.assertTrue(
                self.wd.exists(
                    "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
                ), rule,
            )

    def test_empty_sample_selection_ignores_stale_files(self):
        for rule, bcftools_mode in (
            ("variants_long_table", False),
            ("variants_long_table_bcftools", True),
        ):
            env = self._setup()
            self.wd.set_python()
            if bcftools_mode:
                env["STUB_BCFTOOLS_MODE"] = "1"
            proc, _, outputs = self.assert_run_ok(
                rule, config={"samples_list": ""}, env_extra=env
            )
            self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n", rule)

    def test_stale_annotations_ignored_for_mixed_and_zero(self):
        for rule, bcftools_mode in (
            ("variants_long_table", False),
            ("variants_long_table_bcftools", True),
        ):
            env = self._setup()
            self.wd.set_python()
            env["STUB_ZERO_SAMPLES"] = "S2"
            if bcftools_mode:
                env["STUB_BCFTOOLS_MODE"] = "1"
            # stale S2 SnpSift/Pangolin from _setup stay in the real dirs
            proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
            rows = self._rows(self.wd.root / outputs[0])
            self.assertEqual([r["SAMPLE"] for r in rows], ["S1"], rule)

            env = self._setup()
            env["STUB_QUERY_MODE"] = "zero"
            if bcftools_mode:
                env["STUB_BCFTOOLS_MODE"] = "1"
            self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(1)\n")
            proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
            self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n", rule)


class AdditionalAnnotationTests(RuleShellTestBase):
    def _setup(self, platform="illumina"):
        self.py_stub("snpEff", SNPEFF_ANN_STUB)
        self.py_stub("SnpSift", SNPSIFT_STUB)
        self.py_stub("bgzip", BGZIP_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.py_stub("bcftools", QUERY_ADDITIONAL_STUB)
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.write("reference/snpeff_db_additional/genome/snpEffectPredictor.bin", "DB")
        self.write("reference/genome.gff", "##gff-version 3\ncustom_contig\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n")
        self.write("reference/snpeff.config.additional", "genome.genome : genome\n")
        for sample, pos, ref, alt in (("S1", 100, "A", "T"), ("S2", 101, "C", "G")):
            self.write(
                f"variants/ivar/{sample}.sorted.vcf.gz",
                "##fileformat=VCFv4.2\n#CHROM\tPOS\n"
                f"custom_contig\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\n",
            )
            self.write(
                f"variants/ivar/consensus/bcftools/pangolin/{sample}.pangolin.csv",
                f"taxon,lineage\n{sample},B.{sample[1]}\n",
            )
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        self.args_log = self.wd.root / "ann_args.log"
        env = {
            "TMPDIR": str(self.tmpdir),
            "STUB_ARGS_LOG": str(self.args_log),
        }
        if platform == "nanopore":
            env["STUB_NANOPORE_MODE"] = "1"
        return env

    def _rows(self, path):
        with open(path, newline="", encoding="utf-8-sig") as fh:
            return list(csv.DictReader(fh))

    def test_additional_annotation_ivar_numeric_and_paths(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertAlmostEqual(float(rows[1]["AF"]), 0.34)
        self.assertEqual(rows[0]["CALLER"], "ivar")
        self.assertEqual(rows[0]["GENE"], "gene1")
        calls = [json.loads(line) for line in self.args_log.read_text().splitlines()]
        snp = [c for c in calls if c["cmd"] == "snpEff"][0]
        # snpEff configured with the declared DB/config paths (absolute), cwd
        # is per-run scratch rather than the repo root
        arg_real = [os.path.realpath(a) for a in snp["args"]]
        self.assertIn(
            os.path.realpath(self.wd.root / "reference/snpeff_db_additional"), arg_real
        )
        self.assertIn(
            os.path.realpath(self.wd.root / "reference/snpeff.config.additional"), arg_real
        )
        self.assertNotEqual(os.path.realpath(snp["cwd"]), os.path.realpath(self.wd.root))
        self.assert_no_path("bcftools_query_additional")
        self.assert_no_path("snpsift_additional")
        self.assert_no_path("pangolin_additional")
        self.assert_no_path("variants/ivar/additional_annotation")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_additional_annotation_nanopore_artic_minion_caller(self):
        env = self._setup(platform="nanopore")
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"platform": "nanopore"},
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual(rows[0]["CALLER"], "artic_minion")
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertEqual(rows[0]["GENE"], "gene1")

    def test_zero_variant_placeholder_without_python(self):
        env = self._setup()
        env["STUB_QUERY_MODE"] = "zero"
        # unmatched literal pangolin glob (zero-variant gate skips producer)
        self.wd.root.joinpath("variants/ivar/consensus/bcftools/pangolin").rename(
            self.wd.root / "pangolin_off"
        )
        self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(1)\n")
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_mixed_cohort_zero_variant_sample_pruned(self):
        env = self._setup()
        env["STUB_ZERO_SAMPLES"] = "S2"
        (self.wd.root / "variants/ivar/consensus/bcftools/pangolin/S2.pangolin.csv").unlink()
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1"])
        self.assertAlmostEqual(float(rows[0]["AF"]), 0.40)
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_skip_pangolin_unmatched_glob_keeps_rows(self):
        env = self._setup()
        self.wd.root.joinpath("variants/ivar/consensus/bcftools/pangolin").rename(
            self.wd.root / "pangolin_off"
        )
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertNotIn("LINEAGE", rows[0])

    def test_zero_input_creates_output_dir(self):
        env = self._setup()
        import shutil
        shutil.rmtree(self.wd.root / "variants/ivar")
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            input_override={0: [], 4: []},
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertTrue((self.wd.root / "variants/ivar").is_dir())

    def test_stale_per_sample_files_subset_skip_and_mixed(self):
        # subset by samples_list: stale S2 VCF/Pangolin stay on disk but are
        # excluded; S1 retains LINEAGE
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={
                "additional_annotation": "reference/genome.gff",
                "samples_list": "S1",
            },
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1"])
        self.assertEqual(rows[0]["LINEAGE"], "B.1")
        self.assertTrue(self.wd.exists("variants/ivar/S2.sorted.vcf.gz"))

        # skip_pangolin=true excludes stale pangolin S1/S2 files
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={
                "additional_annotation": "reference/genome.gff",
                "skip_pangolin": True,
            },
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1", "S2"])
        self.assertNotIn("LINEAGE", rows[0])
        self.assertTrue(
            self.wd.exists(
                "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
            )
        )

        # mixed cohort: stale S2 pangolin remains while S2 query is zero
        env = self._setup()
        env["STUB_ZERO_SAMPLES"] = "S2"
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        rows = self._rows(self.wd.root / outputs[0])
        self.assertEqual([r["SAMPLE"] for r in rows], ["S1"])

        # zero-variant cohort with stale pangolin files: placeholder only
        env = self._setup()
        env["STUB_QUERY_MODE"] = "zero"
        self.wd.set_python(f"#!{PY}\nimport sys\nsys.exit(1)\n")
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")

    def test_empty_sample_selection_ignores_stale_files(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "additional_annotation",
            config={
                "additional_annotation": "reference/genome.gff",
                "samples_list": "",
            },
            env_extra=env,
        )
        self.assertEqual(self.wd.read(outputs[0]), "SAMPLE\n")
        self.assertTrue(
            self.wd.exists(
                "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
            )
        )

    def test_tool_and_python_failures_clear_output(self):
        env = self._setup()
        self.write("variants/ivar/additional_variants_long_table.csv", "STALE")
        env["STUB_SNPEFF_FAIL"] = "1"
        self.assert_run_fails(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        self.assert_no_path("variants/ivar/additional_variants_long_table.csv")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

        env = self._setup()
        env["STUB_SNPSIFT_FAIL"] = "1"
        self.assert_run_fails(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        self.assert_no_path("variants/ivar/additional_variants_long_table.csv")

        env = self._setup()
        self.wd.set_python(
            f"""#!{PY}
import sys
out = sys.argv[sys.argv.index("--output_file") + 1]
open(out, "w").write("PARTIAL")
sys.exit(1)
"""
        )
        self.write("variants/ivar/additional_variants_long_table.csv", "STALE")
        self.assert_run_fails(
            "additional_annotation",
            config={"additional_annotation": "reference/genome.gff"},
            env_extra=env,
        )
        self.assert_no_path("variants/ivar/additional_variants_long_table.csv")


if __name__ == "__main__":
    import unittest
    unittest.main()
