"""Executed shell tests for build_snpeff_db_additional."""

import gzip
import json
import os

from rule_test_base import RuleShellTestBase, PY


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
if "-config" not in args or "-dataDir" not in args:
    print("missing -config/-dataDir", file=sys.stderr)
    sys.exit(2)
config = args[args.index("-config") + 1]
data_dir = args[args.index("-dataDir") + 1]
if not os.path.isfile(config):
    print("config does not exist: " + config, file=sys.stderr)
    sys.exit(3)
if not os.path.isdir(data_dir):
    print("dataDir does not exist: " + data_dir, file=sys.stderr)
    sys.exit(4)
genome_dir = os.path.join(data_dir, "genome")
os.makedirs(genome_dir, exist_ok=True)
open(os.path.join(genome_dir, "snpEffectPredictor.bin"), "w").write("PREDICTOR")
print("snpEff build ok")
"""


class BuildSnpeffDbAdditionalTests(RuleShellTestBase):
    GFF3 = "##gff-version 3\ncustom_contig\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n"
    GTF = (
        'custom_contig\tx\tgene\t1\t9\t.\t+\t.\tgene_id "g1"; gene_name "g1";\n'
        'custom_contig\tx\texon\t1\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    )

    def _setup(self):
        self.py_stub("snpEff", SNPEFF_BUILD_STUB)
        self.write("reference/genome.fa", ">custom_contig\nACGTACGTAC\n")
        self.write("reference/extra.gff3", self.GFF3)
        self.write("reference/extra.gtf", self.GTF)
        with gzip.open(self.wd.root / "reference/extra.gtf.gz", "wt") as fh:
            fh.write(self.GTF)
        self.write("reference/extra.bed", "custom_contig\t0\t3\n")
        self.tmpdir = self.wd.root / "tmpdir"
        self.tmpdir.mkdir(exist_ok=True)
        self.args_log = self.wd.root / "build_args.log"
        return {
            "TMPDIR": str(self.tmpdir),
            "STUB_ARGS_LOG": str(self.args_log),
        }

    def _calls(self):
        return [json.loads(line) for line in self.args_log.read_text().splitlines()]

    def _check_published(self, ext):
        root = self.wd.root
        self.assertTrue((root / "reference/additional_annotation.gff").is_file())
        db = root / "reference/snpeff_db_additional"
        self.assertTrue((db / "genome/snpEffectPredictor.bin").is_file())
        self.assertEqual(
            (db / "genome/snpEffectPredictor.bin").read_text(), "PREDICTOR"
        )
        genes = db / f"genome/genes.{ext}"
        self.assertTrue(genes.is_symlink(), f"{genes} should be a symlink")
        self.assertTrue(genes.resolve().is_file())
        genome = db / "genomes/genome.fa"
        self.assertTrue(genome.is_symlink())
        self.assertEqual(
            genome.resolve(), (root / "reference/genome.fa").resolve()
        )
        self.assertIn("genome.genome : genome", (root / "reference/snpeff.config.additional").read_text())

    def test_gff3_build_uses_absolute_correct_paths(self):
        env = self._setup()
        proc, _, outputs = self.assert_run_ok(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gff3"},
            env_extra=env,
        )
        call = self._calls()[0]
        self.assertIn("-gff3", call["args"])
        self.assertNotIn("-gtf22", call["args"])
        # old bug passed $PWD/../reference/... after cd .tmp/...; the stub
        # rejects nonexistent -config/-dataDir paths
        self.assertNotIn(".tmp/reference", " ".join(call["args"]))
        self.assertNotEqual(os.path.realpath(call["cwd"]), os.path.realpath(self.wd.root))
        self.assertEqual(
            (self.wd.root / "reference/additional_annotation.gff").read_text(),
            self.GFF3,
        )
        self._check_published("gff")
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_gtf_build_uses_gtf22(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gtf"},
            env_extra=env,
        )
        call = self._calls()[0]
        self.assertIn("-gtf22", call["args"])
        self.assertNotIn("-gff3", call["args"])
        self._check_published("gtf")
        self.assertFalse((self.wd.root / "reference/snpeff_db_additional/genome/genes.gff").exists())
        self.assertEqual(
            (self.wd.root / "reference/additional_annotation.gff").read_text(),
            self.GTF,
        )

    def test_gzipped_gtf_is_gunzipped_and_detected(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gtf.gz"},
            env_extra=env,
        )
        call = self._calls()[0]
        self.assertIn("-gtf22", call["args"])
        self.assertEqual(
            (self.wd.root / "reference/additional_annotation.gff").read_text(),
            self.GTF,
        )
        self._check_published("gtf")

    def test_unsupported_extension_fails_early(self):
        env = self._setup()
        self.assert_run_fails(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.bed"},
            env_extra=env,
        )
        self.assertFalse(self.args_log.exists())
        for out in ("reference/additional_annotation.gff",
                    "reference/snpeff_db_additional",
                    "reference/snpeff.config.additional"):
            self.assert_no_path(out)

    def test_failure_clears_stale_outputs(self):
        env = self._setup()
        env["STUB_SNPEFF_BUILD_FAIL"] = "1"
        self.write("reference/additional_annotation.gff", "STALE")
        self.write("reference/snpeff.config.additional", "STALE")
        self.write("reference/snpeff_db_additional/stale.txt", "STALE")
        self.assert_run_fails(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gff3"},
            env_extra=env,
        )
        for out in ("reference/additional_annotation.gff",
                    "reference/snpeff_db_additional",
                    "reference/snpeff.config.additional"):
            self.assert_no_path(out)
        self.assertEqual(list(self.tmpdir.iterdir()), [])

    def test_rerun_removes_stale_db_files(self):
        env = self._setup()
        self.assert_run_ok(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gff3"},
            env_extra=env,
        )
        self.write("reference/snpeff_db_additional/stale.bin", "STALE")
        self.assert_run_ok(
            "build_snpeff_db_additional",
            config={"additional_annotation": "reference/extra.gff3"},
            env_extra=env,
        )
        self.assert_no_path("reference/snpeff_db_additional/stale.bin")
        self._check_published("gff")


if __name__ == "__main__":
    import unittest
    unittest.main()
