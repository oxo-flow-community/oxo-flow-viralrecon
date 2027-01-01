"""Helpers for real-engine minimal (env-less) rule execution tests.

Runs selected production rule blocks extracted from main.oxoflow in a minimal
workflow with [rules.environment] stripped, using deterministic boundary stubs
on PATH. This exercises the actual oxo-flow scheduler, literal-glob input
substitution, when-gate runtime functions and dependency edges without conda
environments.
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MAIN = REPO / "main.oxoflow"
HEADER = MAIN.read_text().split("[[rules]]", 1)[0]
BLOCK_RE = re.compile(r'\[\[rules\]\]\nname = "([^"]+)"\n(.*?)(?=\n\[\[rules\]\]|\Z)', re.S)


def rule_block(name, strip_depends=True):
    for match in BLOCK_RE.finditer(MAIN.read_text()):
        if match.group(1) == name:
            block = match.group(0)
            block = block.split("\n[rules.resources]", 1)[0]
            if strip_depends:
                block = re.sub(r"^depends_on = .*\n", "", block, flags=re.M)
            return block.rstrip() + "\n"
    raise KeyError(f"rule {name} not found")


def _inline_envvars(envvars):
    """Render a TOML inline table; JSON strings are valid TOML basic strings."""
    items = [f"{json.dumps(k)} = {json.dumps(str(v))}" for k, v in sorted(envvars.items())]
    return "envvars = { " + ", ".join(items) + " }"


def build_workflow(root, names, filename="minimal.oxoflow", strip_depends=True,
                   extra_rules="", head=None, envvars=None):
    root = Path(root)
    body = HEADER if head is None else head
    for name in names:
        block = rule_block(name, strip_depends=strip_depends)
        if envvars:
            block = block.rstrip() + "\n" + _inline_envvars(envvars) + "\n"
        body += "\n" + block
    if extra_rules:
        body += "\n" + extra_rules.strip() + "\n"
    wf = root / filename
    wf.write_text(body)
    return wf


class MinimalRun:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        shutil.copytree(REPO / "scripts", self.root / "scripts")
        shutil.copytree(REPO / "reference", self.root / "reference")
        for name in ("genome.fa", "genome.gff", "primers.bed"):
            src = REPO / "reference" / "fixtures" / name
            dst = self.root / "reference" / name
            if src.is_file() and not dst.exists():
                shutil.copy(src, dst)
        (self.root / "test/fixtures").mkdir(parents=True, exist_ok=True)
        shutil.copy(REPO / "test/fixtures/samplesheet_nanopore.tsv",
                    self.root / "test/fixtures/samplesheet_nanopore.tsv")
        self.stub_dir = self.root / "stub_bin"
        self.stub_dir.mkdir(exist_ok=True)
        self.env = os.environ.copy()
        self.env["PATH"] = f"{self.stub_dir}:{self.env.get('PATH', '')}"
        self.set_python()

    def set_python(self, body=None):
        target = self.stub_dir / "python"
        if body is None:
            target.write_text(f"#!/bin/sh\nexec '{sys.executable}' \"$@\"\n")
        else:
            target.write_text(body if body.startswith("#!") else f"#!/bin/sh\n{body}\n")
        target.chmod(0o755)
        return target

    def write_stub(self, name, body, python=False):
        target = self.stub_dir / name
        if python:
            text = f"#!{sys.executable}\n{body}\n"
        else:
            text = f"#!/bin/sh\nset -euo pipefail\n{body}\n"
        target.write_text(text)
        target.chmod(0o755)
        return target

    def write(self, rel, content, binary=False):
        p = self.root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        if binary:
            p.write_bytes(content)
        else:
            p.write_text(content)
        return p

    def path(self, rel):
        return self.root / rel

    def exists(self, rel):
        return (self.root / rel).exists()

    def read(self, rel):
        return (self.root / rel).read_text()

    def rule_envvars(self):
        """Rule envvars injected via the rule's `envvars` table.

        oxo-flow sanitizes the process environment passed to rule shells, so
        stubs and per-test flags must travel through `envvars`, not os.environ.
        """
        env = {
            "PATH": f"{self.stub_dir}:/usr/local/bin:/usr/bin:/bin:/usr/sbin:/sbin",
        }
        for key, value in self.env.items():
            if key.startswith("STUB_") or key in ("TMPDIR",):
                env[key] = str(value)
        return env

    def workflow(self, names, **kwargs):
        return build_workflow(self.root, names, envvars=self.rule_envvars(), **kwargs)

    def run_engine(self, workflow, *args, timeout=120, samples="first:2", jobs="2",
                   skip_env_setup=True):
        oxo = os.environ.get("OXO", "oxo-flow")
        cmd = [oxo, "run", str(workflow), "--samples", samples, "-j", str(jobs),
               "--rerun", "--quiet", *args]
        if skip_env_setup:
            cmd.append("--skip-env-setup")
        proc = subprocess.run(cmd, cwd=self.root, env=self.env,
                              capture_output=True, text=True, timeout=timeout)
        return proc
