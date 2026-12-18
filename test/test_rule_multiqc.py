"""Executed production-shell tests for the multiqc rule.

Runs the actual multiqc shell from main.oxoflow under bash with boundary stubs
for the multiqc binary and scripts/multiqc_to_custom_csv.py. Verifies strict
optional-input handling, awk failures, custom TSVs, and per-run scratch
isolation (stale symlinks/TSVs cannot leak across reruns or sample subsets).
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from rule_harness import RULES, WORKFLOW, RuleWorkdir, render

MULTIQC_STUB = r'''
import json, os, sys
workdirs = [a for a in sys.argv[1:] if os.path.isdir(a)
            and os.path.basename(a.rstrip("/")) == "multiqc_work"]
capture = os.environ.get("STUB_MULTIQC_CAPTURE")
if capture and workdirs:
    wd = workdirs[-1]
    names = sorted(os.listdir(wd))
    existing = {}
    if os.path.exists(capture):
        try:
            existing = json.load(open(capture))
        except Exception:
            existing = {}
    calls = existing.get("calls", [])
    calls.append({"argv": sys.argv[1:]})
    existing.update({
        "files": names,
        "tsvs": {
            n: open(os.path.join(wd, n)).read()
            for n in names
            if n.startswith("fail_mapped_") and n.endswith(".tsv")
        },
        "calls": calls,
    })
    open(capture, "w").write(json.dumps(existing))
os.makedirs("multiqc_data", exist_ok=True)
open("multiqc_report.html", "w").write("<html>report</html>\n")
open("multiqc_data/multiqc_data.json", "w").write("{}\n")
'''

PYTHON_WRAPPER = r'''
import os, sys
if len(sys.argv) > 1 and sys.argv[1] == "scripts/multiqc_to_custom_csv.py":
    platform = sys.argv[sys.argv.index("--platform") + 1] if "--platform" in sys.argv else "illumina"
    open("summary_variants_metrics_mqc.csv", "w").write("Sample\n")
    if platform == "illumina":
        open("summary_assembly_metrics_mqc.csv", "w").write("Sample\n")
    sys.exit(0)
os.execv(sys.executable, [sys.executable] + sys.argv[1:])
'''


class MultiqcProductionShellTests(unittest.TestCase):
    def _setup(self, tmp):
        wd = RuleWorkdir(tmp)
        wd.write_stub("multiqc", MULTIQC_STUB, interpreter=sys.executable)
        wd.set_python(f"#!{sys.executable}\n" + PYTHON_WRAPPER)
        scratch_tmp = Path(tmp) / "tmpdir"
        scratch_tmp.mkdir()
        return wd, scratch_tmp

    def _render(self, inputs, overrides=None, rule_name="multiqc"):
        rule = RULES[rule_name]
        cfg = dict(WORKFLOW["config"])
        cfg.update({
            "out_dir": "results",
            "platform": "illumina",
            "min_mapped_reads": 1000,
            "multiqc_title": "",
        })
        cfg.update(overrides or {})
        outputs = []
        for out in rule["output"]:
            text = out
            for key, val in cfg.items():
                text = text.replace(f"{{config.{key}}}", render(val))
            outputs.append(text)
        shell = rule["shell"]
        for key, val in cfg.items():
            shell = shell.replace(f"{{config.{key}}}", render(val))
        shell = shell.replace("{input}", " ".join(inputs))
        for idx, out in enumerate(outputs):
            shell = shell.replace(f"{{output[{idx}]}}", out)
        shell = shell.replace("{output}", " ".join(outputs))
        self.assertNotIn("{input", shell)
        self.assertNotIn("{config.", shell)
        self.assertNotIn("{output", shell)
        return shell, outputs

    def _run(self, wd, scratch_tmp, inputs, overrides=None, env_extra=None,
             capture=None, rule_name="multiqc"):
        if capture is not None and Path(capture).exists():
            Path(capture).unlink()
        shell, outputs = self._render(inputs, overrides, rule_name=rule_name)
        script = wd.root / "run_multiqc_production.sh"
        script.write_text(shell)
        env = wd.env.copy()
        env["TMPDIR"] = str(scratch_tmp)
        if capture is not None:
            env["STUB_MULTIQC_CAPTURE"] = str(capture)
        if env_extra:
            env.update(env_extra)
        proc = subprocess.run(
            ["bash", str(script)], cwd=wd.root, env=env,
            capture_output=True, text=True, timeout=120,
        )
        snap = None
        if capture is not None and capture.exists():
            snap = json.loads(capture.read_text())
        return proc, outputs, snap

    def test_missing_optional_flagstat_skips_explicitly(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            # input is listed but absent: the explicit [ -e ] guard must skip
            # it; the empty flagstat loop must skip via [ -f ] without awk noise
            missing = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [missing], capture=capture
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stderr.strip(), "")
            self.assertIn("set -euo pipefail", RULES["multiqc"]["shell"])
            self.assertTrue((wd.root / outputs[0]).exists())
            self.assertEqual(snap["files"], [])
            self.assertEqual(snap["tsvs"], {})
            self.assertEqual(len(snap["calls"]), 2)
            self.assertFalse(wd.exists("multiqc_work"))
            self.assertEqual(list(scratch_tmp.iterdir()), [])

    def test_awk_failure_fails_in_production_shell(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            wd.write_stub(
                "awk",
                "#!/bin/sh\necho 'simulated awk failure' >&2\nexit 2\n",
            )
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [flagstat], capture=capture
            )
            self.assertNotEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("simulated awk failure", proc.stderr)
            self.assertIsNone(snap)
            self.assertFalse(wd.exists("multiqc_work"))
            self.assertEqual(list(scratch_tmp.iterdir()), [])
            self.assertFalse((wd.root / outputs[0]).exists())

    def test_low_mapped_and_zero_fastp_write_custom_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            ignored = "variants/bowtie2/samtools_stats/S1.ivar_trim.sorted.bam.flagstat"
            wd.write(ignored, "0 + 0 mapped (0.00% : N/A)\n")
            fastp = "fastp/S1.fastp.json"
            wd.write(
                fastp,
                '{"summary":{"before_filtering":{"total_reads":100},'
                '"after_filtering":{"total_reads":0}}}\n',
            )
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [flagstat, ignored, fastp], capture=capture
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                snap["tsvs"]["fail_mapped_samples_mqc.tsv"],
                "Sample\tMapped reads\nS1\t0\n",
            )
            self.assertEqual(
                snap["tsvs"]["fail_mapped_reads_mqc.tsv"],
                "Sample\tReads before trimming\nS1\t100\n",
            )
            for out in outputs:
                self.assertTrue((wd.root / out).exists(), out)
            self.assertEqual(len(snap["calls"]), 2)
            self.assertNotIn("-e", snap["calls"][0]["argv"])
            self.assertIn("-e", snap["calls"][1]["argv"])
            self.assertIn("general_stats", snap["calls"][1]["argv"])
            self.assertIn("--ignore", snap["calls"][1]["argv"])
            for scratch in ("multiqc_report.html", "multiqc_data",
                            "summary_variants_metrics_mqc.csv",
                            "summary_assembly_metrics_mqc.csv"):
                self.assertFalse(wd.exists(scratch), scratch)
            self.assertEqual(list(scratch_tmp.iterdir()), [])

    def test_fresh_workdir_nanopore_multiqc_only_declared_outputs(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [flagstat],
                overrides={"platform": "nanopore"}, capture=capture,
                rule_name="multiqc_nanopore",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(len(outputs), 3)
            for out in outputs:
                self.assertTrue((wd.root / out).exists(), out)
            self.assertFalse(
                (wd.root / "results/multiqc/summary_assembly_metrics_mqc.csv").exists()
            )
            self.assertFalse(wd.exists("summary_assembly_metrics_mqc.csv"))
            self.assertEqual(
                snap["tsvs"]["fail_mapped_samples_mqc.tsv"],
                "Sample\tMapped reads\nS1\t0\n",
            )
            self.assertEqual(len(snap["calls"]), 2)
            self.assertNotIn("-e", snap["calls"][0]["argv"])
            self.assertIn("-e", snap["calls"][1]["argv"])
            self.assertIn("scripts/multiqc_config_nanopore.yml",
                          snap["calls"][1]["argv"])
            for scratch in ("multiqc_report.html", "multiqc_data",
                            "summary_variants_metrics_mqc.csv",
                            "summary_assembly_metrics_mqc.csv"):
                self.assertFalse(wd.exists(scratch), scratch)
            self.assertEqual(list(scratch_tmp.iterdir()), [])

            # stale old-port assembly summary is removed on rerun
            wd.write("results/multiqc/summary_assembly_metrics_mqc.csv", "stale")
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [], overrides={"platform": "nanopore"},
                capture=capture, rule_name="multiqc_nanopore",
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertFalse(
                (wd.root / "results/multiqc/summary_assembly_metrics_mqc.csv").exists()
            )
            self.assertEqual(list(scratch_tmp.iterdir()), [])

    def test_rerun_sample_subset_and_removed_inputs_clear_stale_scratch(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            s1 = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            s2 = "variants/bowtie2/samtools_stats/S2.sorted.bam.flagstat"
            wd.write(s1, "0 + 0 mapped (0.00% : N/A)\n")
            wd.write(s2, "0 + 0 mapped (0.00% : N/A)\n")
            # stale legacy scratch from an older fixed-workdir run
            wd.write("multiqc_work/fail_mapped_samples_mqc.tsv",
                     "Sample\tMapped reads\nS2\t0\n")
            os.symlink(wd.root / s2, wd.root / "multiqc_work/S2.sorted.bam.flagstat")
            wd.write("multiqc_data/stale.txt", "stale")
            wd.write("multiqc_report.html", "stale")
            wd.write("summary_variants_metrics_mqc.csv", "stale")

            # run 1: both samples, stale legacy scratch removed and current
            # scratch populated for both
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [s1, s2], capture=capture
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("S1.sorted.bam.flagstat", snap["files"])
            self.assertIn("S2.sorted.bam.flagstat", snap["files"])
            self.assertEqual(
                snap["tsvs"]["fail_mapped_samples_mqc.tsv"],
                "Sample\tMapped reads\nS1\t0\nS2\t0\n",
            )
            self.assertFalse(wd.exists("multiqc_work"))
            self.assertFalse(wd.exists("multiqc_data"))
            self.assertFalse(wd.exists("multiqc_report.html"))
            self.assertFalse(wd.exists("summary_variants_metrics_mqc.csv"))
            self.assertFalse(wd.exists("summary_assembly_metrics_mqc.csv"))
            self.assertEqual(len(snap["calls"]), 2)
            self.assertEqual(list(scratch_tmp.iterdir()), [])

            # run 2: sample subset S1 only; S2 file remains on disk but must
            # not appear in the per-run multiqc_work or custom TSV
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [s1], capture=capture
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                snap["files"],
                ["S1.sorted.bam.flagstat", "fail_mapped_samples_mqc.tsv"],
            )
            self.assertNotIn("S2.sorted.bam.flagstat", snap["files"])
            self.assertEqual(
                snap["tsvs"]["fail_mapped_samples_mqc.tsv"],
                "Sample\tMapped reads\nS1\t0\n",
            )
            self.assertEqual(list(scratch_tmp.iterdir()), [])

            # run 3: no inputs; no stale symlinks or TSVs may remain
            proc, outputs, snap = self._run(
                wd, scratch_tmp, [], capture=capture
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(snap["files"], [])
            self.assertEqual(snap["tsvs"], {})
            self.assertEqual(len(snap["calls"]), 2)
            self.assertFalse(wd.exists("multiqc_work"))
            self.assertTrue((wd.root / outputs[0]).exists())
            self.assertEqual(list(scratch_tmp.iterdir()), [])

    def test_production_shell_with_gawk_when_available(self):
        gawk = shutil.which("gawk")
        if not gawk:
            self.skipTest("gawk not installed")
        with tempfile.TemporaryDirectory() as tmp:
            wd, scratch_tmp = self._setup(tmp)
            capture = Path(tmp) / "capture.json"
            bindir = Path(tmp) / "gawk_bin"
            bindir.mkdir()
            (bindir / "awk").symlink_to(gawk)
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            proc, _, snap = self._run(
                wd, scratch_tmp, [flagstat], capture=capture,
                env_extra={"PATH": f"{bindir}:{wd.env['PATH']}"},
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(
                snap["tsvs"]["fail_mapped_samples_mqc.tsv"],
                "Sample\tMapped reads\nS1\t0\n",
            )
            self.assertEqual(list(scratch_tmp.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
