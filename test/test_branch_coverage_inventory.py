"""Drift and honesty checks for test/branch_coverage_inventory.json.

The inventory classifies every rule in main.oxoflow by its live-default
outcome (executed / runtime-skipped / plan-skipped), records the when-gate
atoms and executed-test evidence, and documents why the default live run
skips 14 rule instances and how to execute them.  These tests fail when the
inventory drifts from the workflow rule file, the shipped config defaults,
the truth-table model, or the test evidence it cites.
"""

import json
import re
import sys
import tomllib
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MAIN = REPO / "main.oxoflow"
INVENTORY_PATH = REPO / "test/branch_coverage_inventory.json"
ENGINE_RUNS = REPO / "test/check_engine_runs.py"

sys.path.insert(0, str(REPO / "test"))
import test_branch_truth_table as tt  # noqa: E402

with open(MAIN, "rb") as _fh:
    WORKFLOW = tomllib.load(_fh)
RULES = WORKFLOW["rules"]
RULES_BY_NAME = {rule["name"]: rule for rule in RULES}
INVENTORY = json.loads(INVENTORY_PATH.read_text())

EXCLUDED_MODULES = {
    "test_static_workflow.py",
    "test_branch_truth_table.py",
    "test_branch_coverage_inventory.py",
    "test_env_audit.py",
    "test_harness.py",
    "test_scripts.py",
}
EXEC_MODULES = sorted(
    p.name for p in (REPO / "test").glob("test_*.py")
    if p.name not in EXCLUDED_MODULES
)
MODULE_TEXT = {name: (REPO / "test" / name).read_text() for name in EXEC_MODULES}
ENGINE_SOURCE = ENGINE_RUNS.read_text()
ENGINE_SCENARIOS = sorted(re.findall(r"^def (scenario_\w+)\(", ENGINE_SOURCE, re.M))

RUNTIME_SKIPPED = {
    "consensus_call", "consensus_filter", "nextclade", "pangolin",
    "plot_base_density", "snpeff_ann", "snpsift_extract",
}
HARDENED = {
    "consensus_call", "consensus_call_wgs", "consensus_filter",
    "consensus_filter_bcftools", "consensus_ivar", "consensus_ivar_wgs",
    "snpeff_ann", "snpsift_extract", "pangolin", "pangolin_run_updated",
    "nextclade", "plot_base_density",
}


def has_name(text, name):
    return bool(re.search(
        r"(?<![A-Za-z0-9_])" + re.escape(name) + r"(?![A-Za-z0-9_])", text
    ))


def expected_runtime_atoms(when):
    if not when:
        return []
    atoms = []
    if "reads_count('fastp/" in when:
        atoms.append("reads_count_fastp_gt_zero")
    if "reads_count('fastq/" in when:
        atoms.append("reads_count_nanopore_gt_min_guppyplex")
    if "min_mapped_reads" in when and "regex_extract(" in when:
        atoms.append("mapped_reads_gt_min_mapped_reads")
    if "bcftools_stats" in when and "regex_extract(" in when:
        atoms.append("variant_records_gt_zero")
    return atoms


def expected_config_atoms(when):
    return sorted(set(re.findall(r"config\.([A-Za-z0-9_]+)", when or "")))


class InventoryDriftTests(unittest.TestCase):
    def setUp(self):
        self.entries = INVENTORY["rules"]
        self.by_name = {entry["name"]: entry for entry in self.entries}
        self.plan = tt.expected_plan(dict(tt.DEFAULTS))

    def test_schema_and_rule_set_match_workflow(self):
        self.assertEqual(
            INVENTORY["schema"],
            "oxo-flow-viralrecon-branch-coverage-inventory/v1")
        self.assertEqual(
            [entry["name"] for entry in self.entries],
            [rule["name"] for rule in RULES])
        self.assertEqual(len(set(self.by_name)), len(self.entries))
        self.assertEqual(INVENTORY["source"]["rule_count"], len(RULES))
        deps = sum(len(rule.get("depends_on", [])) for rule in RULES)
        self.assertEqual(INVENTORY["source"]["dependencies"], deps)
        self.assertEqual(
            INVENTORY["summary"]["total_rules"], len(RULES))
        self.assertEqual(
            INVENTORY["summary"]["remaining_unreferenced_or_unexecuted_rules"],
            0)

    def test_when_gate_and_atoms_match_rule_file(self):
        for rule in RULES:
            name = rule["name"]
            with self.subTest(rule=name):
                entry = self.by_name[name]
                when = rule.get("when")
                self.assertEqual(entry["when"], when)
                catoms = expected_config_atoms(when)
                ratoms = expected_runtime_atoms(when)
                self.assertEqual(entry["config_atoms"], catoms)
                self.assertEqual(entry["runtime_atoms"], ratoms)
                expected_kind = (
                    "none" if not when
                    else ("static+runtime" if ratoms else "static"))
                self.assertEqual(entry["gate_kind"], expected_kind)
                self.assertIn(
                    entry["live_default"],
                    {"executed", "runtime_skipped", "plan_skipped"})
                self.assertTrue(entry["live_reason"].strip())

    def test_live_default_classification_matches_plan_and_host_evidence(self):
        run_set = {name for name, state in self.plan.items() if state}
        skip_set = {name for name, state in self.plan.items() if not state}
        self.assertLessEqual(RUNTIME_SKIPPED, run_set)
        executed = run_set - RUNTIME_SKIPPED
        self.assertEqual(len(run_set), 53)
        self.assertEqual(len(executed), 46)
        self.assertEqual(len(RUNTIME_SKIPPED), 7)
        self.assertEqual(len(skip_set), 62)

        live = INVENTORY["live_default"]
        self.assertEqual(
            live["distinct_rule_classification"]["executed"],
            sorted(executed))
        self.assertEqual(
            live["distinct_rule_classification"]["runtime_skipped"],
            sorted(RUNTIME_SKIPPED))
        self.assertEqual(
            live["distinct_rule_classification"]["plan_skipped"],
            sorted(skip_set))
        for name, state in self.plan.items():
            expected = (
                "executed" if name in executed else
                ("runtime_skipped" if name in RUNTIME_SKIPPED
                 else "plan_skipped"))
            self.assertEqual(self.by_name[name]["live_default"], expected, name)
        self.assertEqual(
            live["host_observation"]["succeeded_rule_invocations"], 66)
        self.assertEqual(
            live["host_observation"]["skipped_rule_invocations"], 14)
        self.assertEqual(live["host_observation"]["failed_rule_invocations"], 0)
        self.assertEqual(live["host_observation"]["exit_code"], 0)
        self.assertEqual(
            len(RUNTIME_SKIPPED) * live["host_observation"]["samples"], 14)

        summary = INVENTORY["summary"]
        self.assertEqual(summary["default_live_executed_distinct_rules"], 46)
        self.assertEqual(
            summary["default_live_runtime_skipped_distinct_rules"], 7)
        self.assertEqual(
            summary["default_live_plan_skipped_distinct_rules"], 62)
        self.assertIn("historical", live["host_observation"]["historical_note"].lower())
        self.assertIn("no new host live run", live["host_observation"]["historical_note"].lower())
        self.assertEqual(summary["shell_executed_test_rules"], len(RULES))
        self.assertEqual(summary["hardened_rules"], len(HARDENED))

    def test_runtime_skipped_explanation_is_specific_and_complete(self):
        live = INVENTORY["live_default"]
        text = live["why_14_rule_instances_skipped"]
        for name in RUNTIME_SKIPPED:
            self.assertIn(name, text)
            self.assertIn("variant_records_gt_zero",
                          self.by_name[name]["runtime_atoms"])
            self.assertIn("bcftools_stats", self.by_name[name]["when"])
        self.assertIn("7 rules x 2 samples = 14", text)
        self.assertIn("zero variant records", text)
        self.assertEqual(len(live["what_is_needed_to_execute_the_14_live"]), 2)
        self.assertIn("non-zero", live["what_is_needed_to_execute_the_14_live"][0])
        self.assertIn("62", live["why_62_planned_rules_are_statically_skipped"])
        assessment = live["default_config_profile_assessment"]
        self.assertEqual(assessment["repo_defaults"]["platform"], "illumina")
        self.assertEqual(
            assessment["repo_defaults"]["fastq_dir"],
            "test/fixtures/raw_nanopore")
        self.assertIn("host profile choice", assessment["conclusion"])
        self.assertIn("not a repo default defect", assessment["conclusion"])

    def test_shell_test_evidence_matches_scan_and_modules_exist(self):
        for rule in RULES:
            name = rule["name"]
            with self.subTest(rule=name):
                tests = self.by_name[name]["tests"]
                self.assertEqual(tests["status"], "executed")
                modules = sorted(
                    mod for mod in EXEC_MODULES
                    if has_name(MODULE_TEXT[mod], name))
                self.assertEqual(tests["shell_test_modules"], modules)
                self.assertTrue(modules)
                for mod in modules:
                    self.assertTrue((REPO / "test" / mod).is_file(), mod)
                for scenario_ref in tests["engine_scenarios"]:
                    prefix = "test/check_engine_runs.py:"
                    self.assertTrue(scenario_ref.startswith(prefix))
                    scenario = scenario_ref[len(prefix):]
                    self.assertIn(scenario, ENGINE_SCENARIOS)
        for name in ("multiqc", "multiqc_nanopore"):
            mods = self.by_name[name]["tests"]["shell_test_modules"]
            self.assertIn("test_rule_multiqc.py", mods)
            self.assertIn("test_audit_g2_multiqc.py", mods)
        self.assertEqual(
            INVENTORY["summary"]["engine_scenario_groups"],
            len(ENGINE_SCENARIOS))

    def test_static_truth_table_covers_all_static_gates(self):
        branch = INVENTORY["branch_coverage"]["static_when_gates"]
        gated = [rule["name"] for rule in RULES if rule.get("when")]
        always = [rule["name"] for rule in RULES if not rule.get("when")]
        self.assertEqual(branch["gated_rules"], len(gated))
        self.assertEqual(branch["always_on_rules"], always)
        self.assertEqual(always, ["prepare_genome"])
        all_atoms = sorted({
            atom for rule in RULES
            for atom in expected_config_atoms(rule.get("when"))
        })
        self.assertEqual(branch["config_atoms_covered"], all_atoms)
        self.assertEqual(
            INVENTORY["summary"]["truth_table_scenarios"],
            len(tt.SCENARIOS))
        matrix = []
        for _scenario, overrides in tt.SCENARIOS:
            cfg = dict(tt.DEFAULTS)
            cfg.update(overrides)
            matrix.append(tt.expected_plan(cfg))
        for name in gated:
            states = {plan[name] for plan in matrix}
            self.assertEqual(states, {True, False}, name)
        self.assertTrue(branch["mutation_self_tests"])

    def test_runtime_gate_branch_evidence_is_referenced(self):
        branch = INVENTORY["branch_coverage"]["runtime_when_gates"]
        atom_rules = {}
        for rule in RULES:
            for atom in expected_runtime_atoms(rule.get("when")):
                atom_rules.setdefault(atom, []).append(rule["name"])
        self.assertEqual(sorted(branch), sorted(atom_rules))
        for atom, rules in atom_rules.items():
            with self.subTest(atom=atom):
                gate = branch[atom]
                self.assertEqual(gate["rules"], sorted(rules))
                self.assertTrue(gate["true_executed"])
                self.assertTrue(gate["false_executed"])
                for refs in (gate["true_executed"], gate["false_executed"]):
                    for ref in refs:
                        for scenario in re.findall(
                                r"scenario_\w+", ref):
                            self.assertIn(scenario, ENGINE_SCENARIOS, ref)
        fastp = branch["reads_count_fastp_gt_zero"]
        self.assertIn("scenario_fastp_empty_reads_gate",
                      " ".join(fastp["true_executed"]))
        self.assertIn("scenario_fastp_empty_reads_gate",
                      " ".join(fastp["false_executed"]))
        self.assertIn("scenario_fastp_empty_reads_gate", ENGINE_SCENARIOS)
        self.assertIn("scenario_gated_variant_consensus_family",
                      ENGINE_SOURCE)

    def test_hardened_rules_and_mutation_evidence(self):
        hardening = INVENTORY["hardening"]
        self.assertEqual(set(hardening["hardened_rules"]), HARDENED)
        for name in HARDENED:
            with self.subTest(rule=name):
                shell = RULES_BY_NAME[name]["shell"]
                for needle in ("set -euo pipefail", "assert_not_input",
                               "mktemp -d", "trap "):
                    self.assertIn(needle, shell)
                entry = self.by_name[name]["tests"]
                self.assertTrue(entry["hardened"])
                self.assertIn("test_rule_branch_coverage_phase4.py",
                              entry["shell_test_modules"])
                self.assertTrue(entry["engine_scenarios"])
        phase4 = (REPO / "test/test_rule_branch_coverage_phase4.py").read_text()
        for name in HARDENED:
            self.assertIn(name, phase4)
        for key in ("test/test_rule_consensus.py",
                    "test/test_rule_variants.py",
                    "test/check_engine_runs.py"):
            self.assertIn(key, hardening["mutation_and_failure_tests"])
        self.assertIn(
            "scenario_gated_variant_consensus_family",
            " ".join(hardening["mutation_and_failure_tests"][
                "test/check_engine_runs.py"]))
        self.assertTrue(INVENTORY["deviations_and_fixes"])


if __name__ == "__main__":
    unittest.main()
