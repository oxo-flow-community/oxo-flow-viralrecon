"""Nanopore MultiQC path-wiring and populated-fields regression tests."""
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import RULES, WORKFLOW, RuleWorkdir, render

PY = sys.executable

MULTIQC_STUB = r"""
import json, os, sys
args = sys.argv[1:]
workdirs = [a for a in args if os.path.isdir(a)
            and os.path.basename(a.rstrip("/")) == "multiqc_work"]
if workdirs:
    wd = workdirs[-1]
    names = sorted(os.listdir(wd))
    capture = os.environ.get("STUB_CAPTURE")
    if capture:
        open(capture, "w").write(json.dumps(names))
    os.makedirs("multiqc_data", exist_ok=True)
    def sample_files(suffix):
        return sorted(n for n in names if n.endswith(suffix))
    samples = sorted(n[:-len(".mapped.sorted.bam.flagstat")]
                     for n in names if n.endswith(".mapped.sorted.bam.flagstat"))
    if not samples:
        samples = ["S1"]
    general = {}
    for sample in samples:
        general[sample] = {
            "kraken-pct_unclassified": 95.5 if (sample + ".report.txt") in names else 0.0,
            "mosdepth-median_coverage": 80.0,
            "mosdepth-1_x_pc": 99.0,
            "mosdepth-10_x_pc": 75.0,
        }
    bc = {}
    for sample in samples:
        bc[sample] = {"number_of_SNPs": 42, "number_of_indels": 7}
    yamls = {
        "multiqc_samtools_flagstat.yaml": {s: {"mapped_passed": 1234} for s in samples},
        "multiqc_general_stats.yaml": general,
        "multiqc_bcftools_stats.yaml": bc,
        "multiqc_snpeff.yaml": {s: {"MISSENSE": 5} for s in samples},
        "multiqc_quast.yaml": {s: {"# N's per 100 kbp": 0.0} for s in samples},
        "multiqc_pangolin.yaml": {s: {"lineage": "B.1"} for s in samples},
        "multiqc_nextclade_clade.yaml": {s: {"clade": "20I"} for s in samples},
    }
    for name, data in yamls.items():
        open(os.path.join("multiqc_data", name), "w").write(json.dumps(data))
open("multiqc_report.html", "w").write("<html>report</html>\n")
os.makedirs("multiqc_data", exist_ok=True)
"""


class NanoporeMultiqcAuditTests(unittest.TestCase):
    def _render(self, inputs):
        rule = RULES["multiqc_nanopore"]
        cfg = dict(WORKFLOW["config"])
        cfg.update({"out_dir": "results", "platform": "nanopore",
                    "min_mapped_reads": 1000, "multiqc_title": ""})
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
        for i, out in enumerate(outputs):
            shell = shell.replace(f"{{output[{i}]}}", out)
        shell = shell.replace("{output}", " ".join(outputs))
        for marker in ("{input", "{config.", "{output"):
            self.assertNotIn(marker, shell)
        return shell, outputs

    def test_expand_inputs_match_nanopore_producers(self):
        rule = RULES["multiqc_nanopore"]
        patterns = []
        for item in rule["expand_inputs"]:
            pat = item["pattern"]
            for key, val in item.get("variables", {}).items():
                if val == "config.samples_list":
                    pat = pat.replace("{" + key + "}", "S1")
                else:
                    pat = pat.replace("{" + key + "}", str(val))
            patterns.append(pat)
        for expected in (
            "kraken2/S1.report.txt",
            "variants/bcftools_stats/S1.bcftools.stats.txt",
            "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
            "variants/mosdepth/S1.reference.mosdepth.global.dist.txt",
        ):
            self.assertIn(expected, patterns)
        self.assertNotIn("kraken2/S1.kraken2.report.txt", patterns)
        self.assertNotIn("variants/ivar/S1.bcftools_stats.txt", patterns)

    def test_production_shell_populates_nanopore_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd = RuleWorkdir(Path(tmp) / "wd")
            (wd.root / "tmp").mkdir()
            wd.write_stub("multiqc", MULTIQC_STUB, interpreter=PY)
            wd.env["PATH"] = f"{wd.stub_dir}:{wd.env['PATH']}"
            # minimal JSON-backed yaml module so the real custom-CSV script
            # runs without the optional PyYAML dependency in CI.
            wd.write("scripts/yaml.py", "import json\nsafe_load = json.load\n")
            capture = Path(tmp) / "staged.json"
            wd.env["STUB_CAPTURE"] = str(capture)
            inputs = [
                "kraken2/S1.report.txt",
                "variants/bcftools_stats/S1.bcftools.stats.txt",
                "variants/bowtie2/samtools_stats/S1.mapped.sorted.bam.flagstat",
                "variants/mosdepth/S1.reference.mosdepth.global.dist.txt",
                "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
            ]
            for rel in inputs:
                wd.write(rel, "fixture\n")
            shell, outputs = self._render(inputs)
            script = wd.root / "run_multiqc_np.sh"
            script.write_text(shell)
            env = wd.env.copy()
            env["TMPDIR"] = str(wd.root / "tmp")
            proc = subprocess.run(["bash", str(script)], cwd=wd.root, env=env,
                                  capture_output=True, text=True, timeout=120)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            staged = json.loads(capture.read_text())
            for name in ("S1.report.txt", "S1.bcftools.stats.txt",
                         "S1.mapped.sorted.bam.flagstat",
                         "S1.reference.mosdepth.global.dist.txt",
                         "all_samples_amplicon_coverage_mqc.tsv"):
                self.assertIn(name, staged)
            for out in outputs:
                self.assertTrue((wd.root / out).exists(), out)
            csv_text = (wd.root / outputs[2]).read_text()
            self.assertIn("# Mapped reads", csv_text)
            self.assertIn("95.5", csv_text)
            self.assertIn("80.0", csv_text)
            self.assertIn("42", csv_text)
            self.assertIn("7", csv_text)
            self.assertNotIn(",NA\n", csv_text)
            self.assertEqual(list((wd.root / "tmp").iterdir()), [])


if __name__ == "__main__":
    unittest.main()
