"""Shared base for executed rule-shell tests."""

import gzip
import os
import sys
import tempfile
import unittest
from pathlib import Path

from rule_harness import RuleWorkdir

PY = sys.executable


class RuleShellTestBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.wd = RuleWorkdir(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    # --- fixture helpers -------------------------------------------------
    def write_gz(self, rel, text):
        p = self.wd.root / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(p, "wt") as fh:
            fh.write(text)
        return rel

    def write_file(self, rel, text):
        return self.wd.write(rel, text)

    def write(self, rel, content, mode="w"):
        return self.wd.write(rel, content, mode=mode)

    def py_stub(self, name, body):
        return self.wd.write_stub(name, body, interpreter=PY)

    def sh_stub(self, name, body):
        return self.wd.write_stub(name, body)

    def exec_rule(self, rule, **kwargs):
        return self.wd.run_rule(rule, **kwargs)

    def assert_run_ok(self, rule, **kwargs):
        proc, inputs, outputs = self.exec_rule(rule, **kwargs)
        self.assertEqual(
            proc.returncode, 0,
            f"{rule} failed rc={proc.returncode}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        return proc, inputs, outputs

    def assert_run_fails(self, rule, **kwargs):
        proc, inputs, outputs = self.exec_rule(rule, **kwargs)
        self.assertNotEqual(
            proc.returncode, 0,
            f"{rule} unexpectedly succeeded\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}",
        )
        return proc, inputs, outputs

    def assert_no_path(self, rel):
        self.assertFalse((self.wd.root / rel).exists(), f"{rel} should not exist")
