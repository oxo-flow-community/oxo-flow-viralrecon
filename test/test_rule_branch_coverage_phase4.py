"""Phase 4 branch-coverage hardening tests.

Covers the 12 consensus/filter/annotation/pangolin/nextclade/plot rules that
were hardened with the shared ``assert_not_input`` guard, strict input
validation, and fail-closed output checks.  Runtime tests prove the guard
refuses to clear an output that aliases an input, and that disabling the guard
deletes the input (mutation self-test).  Static tests guard the helper and
require every declared output to participate in the guard.
"""

import subprocess
import unittest
from pathlib import Path

from rule_harness import RULES
from rule_test_base import RuleShellTestBase


HARDENED_RULES = (
    "consensus_call",
    "consensus_call_wgs",
    "consensus_filter",
    "consensus_filter_bcftools",
    "consensus_ivar",
    "consensus_ivar_wgs",
    "snpeff_ann",
    "snpsift_extract",
    "pangolin",
    "pangolin_run_updated",
    "nextclade",
    "plot_base_density",
)


class Phase4Base(RuleShellTestBase):
    def setUp(self):
        super().setUp()
        self.tmpdir = self.wd.root / "tmp"
        self.tmpdir.mkdir(exist_ok=True)
        self.wd.env["TMPDIR"] = str(self.tmpdir)

    def reset(self):
        self._tmp.cleanup()
        self.setUp()

    def assert_scratch_clean(self):
        self.assertEqual(list(self.tmpdir.iterdir()), [],
                         f"scratch leftover under {self.tmpdir}")

    def run_custom_shell(self, shell):
        script = self.wd.root / "_mutated_rule.sh"
        script.write_text(shell)
        return subprocess.run(
            ["bash", str(script)], cwd=self.wd.root, env=self.wd.env,
            capture_output=True, text=True, timeout=120)


class InputInsideOutputGuardTests(Phase4Base):
    def test_every_output_refuses_to_alias_input_and_mutation_deletes_it(self):
        for rule in HARDENED_RULES:
            for out_idx in range(len(RULES[rule]["output"])):
                with self.subTest(rule=rule, output_index=out_idx):
                    self.reset()
                    _shell0, inputs, _outs0, _cfg = self.wd.expand(rule)
                    input_rel = inputs[0][0]
                    self.assertNotIn("{", input_rel)
                    input_path = self.wd.root / input_rel
                    input_path.parent.mkdir(parents=True, exist_ok=True)
                    input_path.write_text("KEEPME\n")
                    original = input_path.read_bytes()
                    override = {out_idx: input_rel}
                    shell, _inputs, _outs, _cfg = self.wd.expand(
                        rule, output_override=override)
                    proc, _, _ = self.wd.run_rule(
                        rule, output_override=override)
                    self.assertNotEqual(
                        proc.returncode, 0,
                        f"{rule} output[{out_idx}] guard did not refuse")
                    self.assertIn("refusing to clear output", proc.stderr)
                    self.assertEqual(input_path.read_bytes(), original,
                                     f"{rule} output[{out_idx}] input changed")
                    self.assert_scratch_clean()
                    # Mutation: disabling the guard lets the stale clear
                    # delete the aliased input path.
                    mutated = shell.replace(
                        "assert_not_input() {\n",
                        "assert_not_input() {\n    return 0\n", 1)
                    self.assertNotEqual(mutated, shell)
                    mproc = self.run_custom_shell(mutated)
                    self.assertNotEqual(mproc.returncode, 0)
                    self.assertTrue(
                        not input_path.exists()
                        or input_path.read_bytes() != original,
                        f"{rule} output[{out_idx}]: guard-disabled mutation "
                        "did not clear or replace the input")
                    self.assert_scratch_clean()


class HardenedRuleStaticGuardTests(unittest.TestCase):
    def assert_guard_shape(self, rules, names):
        for name in names:
            shell = rules[name]["shell"]
            lines = shell.splitlines()
            self.assertIn("set -euo pipefail", shell, name)
            self.assertIn("resolve_path() {", shell, name)
            self.assertIn("assert_not_input() {", shell, name)
            self.assertIn("cleanup_scratch() { rm -rf -- \"$tmp\"; }",
                          shell, name)
            self.assertIn("trap cleanup_scratch EXIT", shell, name)
            self.assertIn("mktemp -d \"${TMPDIR:-/tmp}/", shell, name)
            guard_lines = [line for line in lines
                           if line.strip().startswith("assert_not_input ")]
            self.assertTrue(guard_lines, f"{name}: no assert_not_input calls")
            for idx in range(len(rules[name]["output"])):
                self.assertTrue(
                    any(f"\"{{output[{idx}]}}\"" in line
                        for line in guard_lines),
                    f"{name}: output[{idx}] not guarded")
            for line in guard_lines:
                self.assertIn('"{input[0]}"', line, name)

    def test_hardened_rules_have_guard_scratch_and_cleanup(self):
        self.assertEqual(len(HARDENED_RULES), 12)
        self.assert_guard_shape(RULES, HARDENED_RULES)

    def test_removing_guard_calls_mutation_breaks_check(self):
        for name in HARDENED_RULES:
            shell = RULES[name]["shell"]
            kept = [line for line in shell.splitlines(keepends=True)
                    if not line.strip().startswith("assert_not_input ")]
            mutated = "".join(kept)
            self.assertNotEqual(mutated, shell, name)
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self.assert_guard_shape(mutated_rules, (name,))

    def test_removing_scratch_trap_mutation_breaks_check(self):
        for name in HARDENED_RULES:
            shell = RULES[name]["shell"]
            mutated = shell.replace("trap cleanup_scratch EXIT\n", "", 1)
            self.assertNotEqual(mutated, shell, name)
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self.assert_guard_shape(mutated_rules, (name,))


if __name__ == "__main__":
    unittest.main()
