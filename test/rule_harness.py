"""Test harness for executing rule shells extracted from main.oxoflow.

It mirrors the engine's placeholder substitution closely enough for unit
tests: {sample}, {threads}, {effective_memory_mb}, {config.KEY}, {input[i]},
{input}, {output[i]}, {output}, {meta.barcode}. External tools are replaced by
executables in a per-test stub_bin prepended to PATH; `python` points at the
interpreter running the tests by default so the bundled scripts execute for
real.
"""

import os
import re
import shutil
import subprocess
import sys
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
with open(REPO / "main.oxoflow", "rb") as _fh:
    WORKFLOW = tomllib.load(_fh)
RULES = {rule["name"]: rule for rule in WORKFLOW["rules"]}


def render(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


class RuleWorkdir:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        shutil.copytree(REPO / "scripts", self.root / "scripts")
        shutil.copytree(REPO / "reference", self.root / "reference")
        # shipped reference fixtures live under reference/fixtures; seed the
        # canonical work paths normally produced by the stage_fasta/gff/
        # primer_bed rules so direct rule-shell tests start from a built
        # reference tree.
        for name in ("genome.fa", "genome.gff", "primers.bed"):
            src = REPO / "reference" / "fixtures" / name
            dst = self.root / "reference" / name
            if src.is_file() and not dst.exists():
                shutil.copy(src, dst)
        shutil.copytree(REPO / "test" / "fixtures", self.root / "test" / "fixtures")
        self.stub_dir = self.root / "stub_bin"
        self.stub_dir.mkdir(exist_ok=True)
        self.env = os.environ.copy()
        self.env["PATH"] = f"{self.stub_dir}:{self.env.get('PATH', '')}"
        self.set_python()

    def set_python(self, body=None):
        """Install the `python` executable used by rule shells in PATH."""
        target = self.stub_dir / "python"
        if body is None:
            target.write_text(
                "#!/bin/sh\n"
                f"exec {shebang_quote(sys.executable)} \"$@\"\n"
            )
        else:
            target.write_text(body if body.startswith("#!") else f"#!/bin/sh\n{body}\n")
        target.chmod(0o755)
        return target

    def write_stub(self, name, body, interpreter=None):
        target = self.stub_dir / name
        if body.startswith("#!"):
            text = body
        elif interpreter:
            text = f"#!{interpreter}\n{body}\n"
        else:
            text = f"#!/bin/sh\nset -euo pipefail\n{body}\n"
        target.write_text(text)
        target.chmod(0o755)
        return target

    def expand(self, rule_name, sample="S1", config=None, input_override=None,
               output_override=None, extra_subs=None):
        rule = RULES[rule_name]
        cfg = dict(WORKFLOW["config"])
        # The engine injects config.samples_list (comma-joined, selected
        # samples) even when [config] does not declare it.
        default_samples = ",".join(
            s for group in WORKFLOW.get("sample_groups", [])
            for s in group.get("samples", [])
        )
        cfg.setdefault("samples_list", default_samples)
        cfg.update(config or {})
        subs = {"sample": sample, "threads": "2", "effective_memory_mb": "1024"}
        subs.update(extra_subs or {})
        raw_inputs = rule.get("input", [])
        if isinstance(raw_inputs, dict):
            raw_inputs = [raw_inputs]
        inputs = []
        for idx, item in enumerate(raw_inputs):
            if input_override and idx in input_override:
                value = input_override[idx]
                inputs.append([value] if isinstance(value, str) else list(value))
                continue
            if isinstance(item, dict):
                # pattern-based input: the engine exposes the base path (e.g.
                # the barcode directory / fastq_dir) to the shell
                inputs.append([self._sub_basic(item.get("path", ""), cfg, subs)])
                continue
            # The real engine passes pattern inputs as literal glob words; it
            # does not expand them. Keep them literal here so shell-level
            # nullglob/unmatched handling is actually exercised.
            expanded = self._sub_basic(item, cfg, subs)
            inputs.append([expanded])
        outputs = []
        for idx, item in enumerate(rule.get("output", [])):
            if output_override and idx in output_override:
                value = output_override[idx]
                outputs.append(value)
            else:
                outputs.append(self._sub_basic(item, cfg, subs))

        def substitute(text):
            text = self._sub_basic(text, cfg, subs)
            text = text.replace("{input}", " ".join(x for grp in inputs for x in grp))
            for idx, grp in enumerate(inputs):
                text = text.replace(f"{{input[{idx}]}}", " ".join(grp))
            text = text.replace("{output}", " ".join(outputs))
            for idx, out in enumerate(outputs):
                text = text.replace(f"{{output[{idx}]}}", out)
            return text

        shell = substitute(rule["shell"])
        return shell, inputs, outputs, cfg

    def run_rule(self, rule_name, sample="S1", config=None, input_override=None,
                 output_override=None, extra_subs=None, env_extra=None, timeout=120):
        shell, inputs, outputs, cfg = self.expand(
            rule_name, sample=sample, config=config,
            input_override=input_override, output_override=output_override,
            extra_subs=extra_subs,
        )
        script = self.root / f"_run_{rule_name}_{sample}.sh"
        script.write_text(shell)
        env = self.env.copy()
        if env_extra:
            env.update({k: str(v) for k, v in env_extra.items()})
        proc = subprocess.run(
            ["bash", str(script)], cwd=self.root, env=env,
            capture_output=True, text=True, timeout=timeout,
        )
        return proc, inputs, outputs

    def path(self, rel):
        return self.root / rel

    def exists(self, rel):
        return (self.root / rel).exists()

    def read(self, rel):
        return (self.root / rel).read_text()

    def write(self, rel, content, mode="w"):
        p = self.root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with open(p, mode) as fh:
            fh.write(content)
        return p

    def _sub_basic(self, text, cfg, subs):
        for key, val in cfg.items():
            text = text.replace(f"{{config.{key}}}", render(val))
        for key, val in subs.items():
            text = text.replace(f"{{{key}}}", str(val))
        return text


def shebang_quote(path):
    return "'" + str(path).replace("'", "'\\''") + "'"
