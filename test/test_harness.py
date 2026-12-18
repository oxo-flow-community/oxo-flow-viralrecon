"""Self-tests for the rule-shell harness's engine-fidelity invariants."""

import tempfile
import unittest

from rule_harness import RuleWorkdir


class HarnessLiteralGlobTests(unittest.TestCase):
    def test_pattern_inputs_stay_literal_not_expanded(self):
        """Reverting harness glob expansion must fail the suite.

        The real engine supplies glob inputs as literal words; the shells
        handle sample selection and zero/unmatched cases explicitly. If the
        harness silently expands matches in Python it would mask shell bugs
        (the original PR #22 review failure mode).
        """
        with tempfile.TemporaryDirectory() as tmp:
            wd = RuleWorkdir(tmp)
            wd.write("variants/ivar/S1.sorted.vcf.gz", "VCF")
            wd.write("variants/ivar/S2.sorted.vcf.gz", "VCF")
            wd.write("variants/ivar/snpeff/S1.snpsift.txt", "TXT")
            wd.write("variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv", "CSV")
            shell, inputs, _, cfg = wd.expand("variants_long_table")
            self.assertEqual(inputs[0], ["variants/ivar/*.sorted.vcf.gz"])
            self.assertEqual(inputs[1], ["variants/ivar/snpeff/*.snpsift.txt"])
            self.assertEqual(
                inputs[2],
                ["variants/ivar/consensus/bcftools/pangolin/*.pangolin.csv"],
            )
            self.assertIn('vcf_input="variants/ivar/*.sorted.vcf.gz"', shell)
            self.assertEqual(cfg["samples_list"], "S1,S2")

    def test_samples_list_override_reaches_shell(self):
        with tempfile.TemporaryDirectory() as tmp:
            wd = RuleWorkdir(tmp)
            shell, _, _, cfg = wd.expand(
                "additional_annotation", config={"samples_list": "S1"}
            )
            self.assertEqual(cfg["samples_list"], "S1")
            self.assertIn('sample_list_csv=$(printf \'%s\' "S1"', shell)


if __name__ == "__main__":
    unittest.main()
