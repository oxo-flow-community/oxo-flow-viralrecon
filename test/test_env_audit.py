"""Offline conda environment pin/reference audit for the G2 review."""
import re
import unittest
import tomllib
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PIN_RE = re.compile(r"^(?:conda-forge|bioconda)::[A-Za-z0-9_.-]+=[^=<>!~*\s]+$")


class EnvAuditTests(unittest.TestCase):
    def test_all_env_dependencies_are_exact_and_channel_qualified(self):
        envs = sorted((REPO / "envs").glob("*.yaml"))
        self.assertTrue(envs)
        for path in envs:
            text = path.read_text()
            self.assertIn("conda-forge", text, path.name)
            self.assertIn("bioconda", text, path.name)
            self.assertNotIn("pip:", text, path.name)
            deps = []
            in_deps = False
            for line in text.splitlines():
                if line.strip() == "dependencies:":
                    in_deps = True
                    continue
                if in_deps:
                    if line.startswith("  - "):
                        deps.append(line.strip()[2:])
                    elif line and not line.startswith(" "):
                        in_deps = False
            self.assertTrue(deps, path.name)
            for dep in deps:
                self.assertRegex(dep, PIN_RE, f"{path.name}: unpinned/malformed {dep}")

    def test_env_references_are_complete_and_used(self):
        workflow = tomllib.loads((REPO / "main.oxoflow").read_text())
        refs = set()
        for rule in workflow["rules"]:
            conda = (rule.get("environment") or {}).get("conda")
            if conda:
                refs.add(conda)
        env_paths = {f"envs/{p.name}" for p in (REPO / "envs").glob("*.yaml")}
        self.assertEqual(refs - env_paths, set())
        self.assertEqual(env_paths - refs, set())

    def test_ci_engine_is_pinned_to_v0_36_1(self):
        ci = (REPO / ".github/workflows/ci.yml").read_text()
        self.assertIn("releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz", ci)
        self.assertNotIn("releases/latest", ci)
        self.assertIn("sha256sum -c -", ci)


if __name__ == "__main__":
    unittest.main()
