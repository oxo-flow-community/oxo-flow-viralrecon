"""Executed checks for the multiqc shell's fail-mapped awk extraction."""

import os
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from rule_harness import RULES


class MultiqcAwkTests(unittest.TestCase):
    def _line(self):
        shell = RULES["multiqc"]["shell"]
        lines = [ln.strip() for ln in shell.splitlines()
                 if "awk" in ln and "mapped" in ln]
        self.assertEqual(len(lines), 1, lines)
        return lines[0]

    def _run_line(self, line, flagstat, awk_bin=None, path_prefix=None):
        script = 'set -euo pipefail\nflagstat="$1"\n' + line + '\nprintf "%s\\n" "$n"\n'
        env = os.environ.copy()
        if path_prefix:
            env["PATH"] = f"{path_prefix}:{env.get('PATH', '')}"
        return subprocess.run(
            ["bash", "-c", script, "bash", str(flagstat)],
            capture_output=True, text=True, env=env, check=False,
        )

    def test_fail_mapped_awk_matches_mapped_count_portably(self):
        line = self._line()
        # Guard against the engine-when \x28 workaround leaking into shells:
        # BusyBox awk rejects it; GNU gawk treats \x28 as an active metachar.
        self.assertNotIn("\\x28", line)
        self.assertIn("mapped [(]", line)
        program = re.search(r"awk '([^']*)'", line).group(1)
        self.assertNotIn("\\x28", program)

        with tempfile.TemporaryDirectory() as tmp:
            flagstat = Path(tmp) / "S1.sorted.bam.flagstat"
            flagstat.write_text("12345 + 6 mapped (99.9% : N/A)\n")
            proc = self._run_line(line, flagstat)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "12345")

            flagstat.write_text("0 + 0 mapped (0.00% : N/A)\n")
            proc = self._run_line(line, flagstat)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout.strip(), "0")

            # Exercise the exact shell line under gawk / BusyBox awk when the
            # host provides them (CI mawk accepts \x28 and masks the bug).
            for alt in ("gawk", "busybox"):
                binary = shutil.which(alt)
                if not binary:
                    continue
                bindir = Path(tmp) / f"bin_{alt}"
                bindir.mkdir()
                link = bindir / "awk"
                if alt == "busybox":
                    link.write_text(f"#!/bin/sh\nexec '{binary}' awk \"$@\"\n")
                    link.chmod(0o755)
                else:
                    link.symlink_to(binary)
                proc = self._run_line(line, flagstat, path_prefix=str(bindir))
                self.assertEqual(proc.returncode, 0, f"{alt}: {proc.stderr}")
                self.assertEqual(proc.stdout.strip(), "0", alt)


if __name__ == "__main__":
    unittest.main()
