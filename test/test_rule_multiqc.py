"""Executed production-shell tests for the multiqc fail-mapped extraction.

Runs the actual multiqc rule shell from main.oxoflow under bash with boundary
stubs for the multiqc binary and scripts/multiqc_to_custom_csv.py. This checks
the production strict-mode and optional-input behavior (not a wrapper).
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from rule_harness import RULES, WORKFLOW, RuleWorkdir, render

MULTIQC_STUB = r'''
import os, sys
os.makedirs("multiqc_data", exist_ok=True)
open("multiqc_report.html", "w").write("<html>report</html>\n")
open("multiqc_data/multiqc_data.json", "w").write("{}\n")
'''

PYTHON_WRAPPER = r'''
import os, sys
if len(sys.argv) > 1 and sys.argv[1] == "scripts/multiqc_to_custom_csv.py":
    open("summary_variants_metrics_mqc.csv", "w").write("Sample\n")
    open("summary_assembly_metrics_mqc.csv", "w").write("Sample\n")
    sys.exit(0)
os.execv(sys.executable, [sys.executable] + sys.argv[1:])
'''


class MultiqcProductionShellTests(unittest.TestCase):
    def _setup(self, tmp):
        wd = RuleWorkdir(tmp)
        wd.write_stub("multiqc", MULTIQC_STUB, interpreter=sys.executable)
        wd.set_python(f"#!{sys.executable}\n" + PYTHON_WRAPPER)
        return wd

    def _render(self, inputs, overrides=None):
        rule = RULES["multiqc"]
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

    def _run(self, wd, inputs, overrides=None, env_extra=None):
        shell, outputs = self._render(inputs, overrides)
        script = wd.root / "run_multiqc_production.sh"
        script.write_text(shell)
        env = wd.env.copy()
        if env_extra:
            env.update(env_extra)
        proc = subprocess.run(
            ["bash", str(script)], cwd=wd.root, env=env,
            capture_output=True, text=True, timeout=120,
        )
        return proc, outputs

    def test_missing_optional_flagstat_skips_explicitly(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd = self._setup(tmp)
            # input is listed but absent: the explicit [ -e ] guard must skip
            # it; the empty flagstat loop must skip via [ -f ] without awk noise
            missing = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            proc, outputs = self._run(wd, [missing])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stderr.strip(), "")
            self.assertIn("set -euo pipefail", RULES["multiqc"]["shell"])
            self.assertTrue((wd.root / outputs[0]).exists())
            self.assertFalse(
                (wd.root / "multiqc_work/fail_mapped_samples_mqc.tsv").exists()
            )

    def test_awk_failure_fails_in_production_shell(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd = self._setup(tmp)
            wd.write_stub(
                "awk",
                "#!/bin/sh\necho 'simulated awk failure' >&2\nexit 2\n",
            )
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            proc, outputs = self._run(wd, [flagstat])
            self.assertNotEqual(proc.returncode, 0, proc.stderr)
            self.assertIn("simulated awk failure", proc.stderr)
            self.assertFalse(
                (wd.root / "multiqc_work/fail_mapped_samples_mqc.tsv").exists()
            )
            self.assertFalse((wd.root / outputs[0]).exists())

    def test_low_mapped_and_zero_fastp_write_custom_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd = self._setup(tmp)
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
            proc, outputs = self._run(wd, [flagstat, ignored, fastp])
            self.assertEqual(proc.returncode, 0, proc.stderr)
            mapped_tsv = (wd.root / "multiqc_work/fail_mapped_samples_mqc.tsv").read_text()
            self.assertEqual(mapped_tsv, "Sample\tMapped reads\nS1\t0\n")
            reads_tsv = (wd.root / "multiqc_work/fail_mapped_reads_mqc.tsv").read_text()
            self.assertEqual(reads_tsv, "Sample\tReads before trimming\nS1\t100\n")
            for out in outputs:
                self.assertTrue((wd.root / out).exists(), out)

    def test_production_shell_with_gawk_when_available(self):
        gawk = shutil.which("gawk")
        if not gawk:
            self.skipTest("gawk not installed")
        with tempfile.TemporaryDirectory() as tmp:
            wd = self._setup(tmp)
            bindir = Path(tmp) / "gawk_bin"
            bindir.mkdir()
            (bindir / "awk").symlink_to(gawk)
            flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
            wd.write(flagstat, "0 + 0 mapped (0.00% : N/A)\n")
            proc, _ = self._run(
                wd, [flagstat], env_extra={"PATH": f"{bindir}:{wd.env['PATH']}"}
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            mapped_tsv = (wd.root / "multiqc_work/fail_mapped_samples_mqc.tsv").read_text()
            self.assertEqual(mapped_tsv, "Sample\tMapped reads\nS1\t0\n")


if __name__ == "__main__":
    unittest.main()
