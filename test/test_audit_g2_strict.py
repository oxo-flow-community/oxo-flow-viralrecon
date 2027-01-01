"""Executed fail-closed/stale-output tests for G2 strict-shell findings."""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import RuleWorkdir

PY = sys.executable

SAMTOOLS_STUB = r"""
import os, sys
args = sys.argv[1:]
if not args:
    sys.exit(2)
if os.environ.get("STUB_SAMTOOLS_FAIL") in ("1", args[0]):
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
sub = args[0]
if sub == "sort":
    open(opt("-o"), "w").write("@HD\tVN:1.6\n")
elif sub == "index":
    open(args[-1] + ".bai", "w").write("BAI\n")
elif sub == "quickcheck":
    p = args[-1]
    sys.exit(0 if os.path.isfile(p) and os.path.getsize(p) > 0 else 1)
elif sub == "stats":
    print("SN\traw total sequences:\t1")
elif sub == "flagstat":
    print("1 + 0 mapped (100.00% : N/A)")
elif sub == "idxstats":
    print("*\t0\t0\t0")
else:
    sys.exit(2)
"""

PICARD_STUB = r"""
import os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "picard_args.txt"), "a").write(" ".join(args) + "\n")
if os.environ.get("STUB_PICARD_FAIL") == "1":
    sys.exit(2)
if "MarkDuplicates" in args:
    out = args[args.index("--OUTPUT") + 1]
    metrics = args[args.index("--METRICS_FILE") + 1]
    open(out, "w").write("@HD\tVN:1.6\n")
    open(metrics, "w").write("metrics\n")
elif "CollectMultipleMetrics" in args:
    base = args[args.index("--OUTPUT") + 1]
    for m in ("alignment_summary_metrics", "base_distribution_by_cycle_metrics",
              "insert_size_metrics", "quality_by_cycle_metrics",
              "quality_distribution_metrics"):
        open(base + "." + m, "w").write("metric\n")
else:
    sys.exit(2)
"""

QUAST_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_QUAST_FAIL") == "1":
    sys.exit(2)
out = args[args.index("--output-dir") + 1]
os.makedirs(out, exist_ok=True)
if os.environ.get("STUB_QUAST_EMPTY") == "1":
    open(os.path.join(out, "report.tsv"), "w").close()
else:
    open(os.path.join(out, "report.tsv"), "w").write("Assembly\t# contigs\nS1\t10\n")
if os.environ.get("STUB_QUAST_FAIL_AFTER") == "1":
    sys.exit(3)
"""

BLAST_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_BLAST_FAIL") == "1":
    sys.exit(2)
out = args[args.index("-out") + 1]
if os.environ.get("STUB_BLAST_EMPTY") == "1":
    open(out, "w").close()
    sys.exit(0)
row = ["c1", "0", "0", "0", "100", "300", "0", "0", "0", "0",
       "0", "0", "0", "0", "1000", "300", "1.0"]
open(out, "w").write("\t".join(row) + "\n")
"""

PLASMID_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_PLASMID_FAIL") == "1":
    sys.exit(2)
sample = args[args.index("-s") + 1]
out = args[args.index("-o") + 1]
d = os.path.join(out, "NO_GROUP", sample)
os.makedirs(d, exist_ok=True)
open(os.path.join(d, "plasmid.fa"), "w").write(">p\nACGT\n")
"""


def write_gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def run_custom_shell(wd, shell, env_extra=None, timeout=60):
    script = wd.root / "_custom_g2_strict.sh"
    script.write_text(shell)
    env = wd.env.copy()
    env["TMPDIR"] = str(wd.root / "tmp")
    if env_extra:
        env.update({k: str(v) for k, v in env_extra.items()})
    return subprocess.run(["bash", str(script)], cwd=wd.root, env=env,
                          capture_output=True, text=True, timeout=timeout)


class StrictAuditBase(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self._n = 0

    def new_wd(self, *stubs):
        self._n += 1
        root = Path(self._tmp.name) / f"wd{self._n}"
        wd = RuleWorkdir(root)
        (root / "tmp").mkdir()
        for name, body in stubs:
            wd.write_stub(name, body, interpreter=PY)
        return wd

    def assert_absent(self, wd, outputs):
        for out in outputs:
            self.assertFalse(wd.exists(out), out)


class BamPicardStrictTests(StrictAuditBase):
    def test_bam_sort_index_success_and_failure(self):
        for rule, inp in (("bam_sort_index", "variants/bowtie2/S1.bam"),
                          ("bam_sort_index_trimmed", "variants/bowtie2/S1.ivar_trim.bam")):
            with self.subTest(rule=rule):
                wd = self.new_wd(("samtools", SAMTOOLS_STUB))
                wd.write(inp, "@HD\tVN:1.6\n")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out in outputs:
                    self.assertTrue(wd.exists(out), out)
                    self.assertGreater(wd.path(out).stat().st_size, 0)
                for out in outputs:
                    wd.write(out, "STALE")
                wd.env["STUB_SAMTOOLS_FAIL"] = "stats"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assert_absent(wd, outputs)

    def test_markduplicates_success_and_failure(self):
        for rule, inp in (("markduplicates", "variants/bowtie2/S1.pre_markdup.sorted.bam"),
                          ("markduplicates_wgs", "variants/bowtie2/S1.pre_markdup.sorted.bam")):
            with self.subTest(rule=rule):
                wd = self.new_wd(("picard", PICARD_STUB), ("samtools", SAMTOOLS_STUB))
                wd.write(inp, "@HD\tVN:1.6\n")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out in outputs:
                    self.assertTrue(wd.exists(out), out)
                    self.assertGreater(wd.path(out).stat().st_size, 0)
                for out in outputs:
                    wd.write(out, "STALE")
                wd.env["STUB_PICARD_FAIL"] = "1"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assert_absent(wd, outputs)

    def test_picard_metrics_success_and_failure(self):
        for rule, inp in (("picard_metrics", "variants/bowtie2/S1.analysis.sorted.bam"),
                          ("picard_metrics_wgs", "variants/bowtie2/S1.analysis.sorted.bam")):
            with self.subTest(rule=rule):
                wd = self.new_wd(("picard", PICARD_STUB))
                wd.write(inp, "@HD\tVN:1.6\n")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out in outputs:
                    self.assertTrue(wd.exists(out), out)
                for out in outputs:
                    wd.write(out, "STALE")
                wd.env["STUB_PICARD_FAIL"] = "1"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assert_absent(wd, outputs)


class QuastBlastPlasmidStrictTests(StrictAuditBase):
    def test_quast_consensus_success_failure_zero(self):
        wd = self.new_wd(("quast.py", QUAST_STUB))
        wd.write("variants/ivar/consensus/bcftools/S1.consensus.fa", ">S1\nACGT\n")
        wd.write("variants/ivar/consensus/bcftools/quast.consensus/report.tsv", "STALE")
        wd.write("variants/ivar/consensus/bcftools/quast.consensus.tsv", "STALE")
        proc, _, outputs = wd.run_rule("quast_consensus")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0] + "/report.tsv"))
        self.assertIn("Assembly", wd.read(outputs[1]))
        # empty report from a successful quast exit must fail closed
        wd.env["STUB_QUAST_EMPTY"] = "1"
        proc, _, outputs = wd.run_rule("quast_consensus")
        self.assertNotEqual(proc.returncode, 0)
        self.assert_absent(wd, outputs)
        # a failing quast with prior stale outputs leaves none published
        wd2 = self.new_wd(("quast.py", QUAST_STUB))
        wd2.write("variants/ivar/consensus/bcftools/S1.consensus.fa", ">S1\nACGT\n")
        wd2.write("variants/ivar/consensus/bcftools/quast.consensus/report.tsv", "STALE")
        wd2.write("variants/ivar/consensus/bcftools/quast.consensus.tsv", "STALE")
        wd2.env["STUB_QUAST_FAIL"] = "1"
        proc, _, outputs = wd2.run_rule("quast_consensus")
        self.assertNotEqual(proc.returncode, 0)
        self.assert_absent(wd2, outputs)
        # zero consensus inputs use the explicit zero-input branch
        wd3 = self.new_wd(("quast.py", QUAST_STUB))
        proc, _, outputs = wd3.run_rule("quast_consensus")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd3.exists(outputs[1]))

    def test_blast_assemblies_success_and_failure(self):
        cases = (
            ("blast_assembly", "assembly/spades/rnaviral/S1.scaffolds.fa.gz", True,
             "assembly/spades/rnaviral/blastn/S1.results.blastn.txt"),
            ("blast_assembly_unicycler", "assembly/unicycler/S1.scaffolds.fa.gz", True,
             "assembly/unicycler/blastn/S1.results.blastn.txt"),
            ("blast_assembly_minia", "assembly/minia/S1.contigs.fa", False,
             "assembly/minia/blastn/S1.results.blastn.txt"),
        )
        for rule, inp, gz, first_out in cases:
            with self.subTest(rule=rule):
                wd = self.new_wd(("blastn", BLAST_STUB))
                if gz:
                    write_gz(wd.path(inp), ">c1\nACGTACGTACGT\n")
                else:
                    wd.write(inp, ">c1\nACGTACGTACGT\n")
                wd.write("reference/blastdb/genome.fa.nin", "DB")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(wd.exists(first_out), first_out)
                self.assertTrue(wd.read(first_out).startswith("stitle\tstaxids"))
                for out in outputs:
                    wd.write(out, "STALE")
                wd.env["STUB_BLAST_FAIL"] = "1"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assert_absent(wd, outputs)

    def test_plasmidid_success_rerun_and_failure(self):
        cases = (
            ("plasmidid", "assembly/spades/rnaviral/S1.scaffolds.fa.gz", True,
             "assembly/spades/rnaviral/plasmidid/S1"),
            ("plasmidid_unicycler", "assembly/unicycler/S1.scaffolds.fa.gz", True,
             "assembly/unicycler/plasmidid/S1"),
            ("plasmidid_minia", "assembly/minia/S1.contigs.fa", False,
             "assembly/minia/plasmidid/S1"),
        )
        for rule, inp, gz, out in cases:
            with self.subTest(rule=rule):
                wd = self.new_wd(("plasmidID", PLASMID_STUB))
                if gz:
                    write_gz(wd.path(inp), ">c1\nACGTACGTACGT\n")
                else:
                    wd.write(inp, ">c1\nACGTACGTACGT\n")
                wd.write(out + "/old.txt", "STALE")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertFalse(wd.exists(out + "/old.txt"))
                self.assertTrue(wd.exists(out + "/plasmid.fa"))
                self.assertFalse(wd.exists(out + "/S1"))
                wd.env["STUB_PLASMID_FAIL"] = "1"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(wd.exists(out))

    def test_plasmidid_stale_nesting_mutation(self):
        wd = self.new_wd(("plasmidID", PLASMID_STUB))
        write_gz(wd.path("assembly/spades/rnaviral/S1.scaffolds.fa.gz"),
                 ">c1\nACGTACGTACGT\n")
        wd.write("assembly/spades/rnaviral/plasmidid/S1/old.txt", "STALE")
        shell, _, _, _ = wd.expand("plasmidid")
        mut = shell.replace('rm -rf -- "$out"\n', "", 1)
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        # legacy mv nested S1 inside the pre-existing output; old top-level
        # result remained, so the rerun-clean assertion fails.
        self.assertTrue(wd.exists("assembly/spades/rnaviral/plasmidid/S1/old.txt"))
        self.assertTrue(wd.exists("assembly/spades/rnaviral/plasmidid/S1/S1/plasmid.fa"))


if __name__ == "__main__":
    unittest.main()
