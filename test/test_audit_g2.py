"""Executed G2 scientific-audit regression tests (stubs/units, offline)."""
import gzip
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rule_harness import RULES, WORKFLOW, RuleWorkdir, render

PY = sys.executable

FREYJA_STUB = r"""
import os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "freyja"), "a").write(" ".join(args) + "\n")
if os.environ.get("STUB_FREYJA_FAIL") == "1":
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
if args and args[0] == "demix":
    out = opt("--output")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w").write("lineage\tabundance\nB.1\t1.0\n")
elif args and args[0] == "boot":
    base = opt("--output_base")
    os.makedirs(os.path.dirname(base), exist_ok=True)
    open(base + "_lineages.csv", "w").write("lineage,abundance\nB.1,1.0\n")
    open(base + "_summarized.csv", "w").write("lineage,abundance\nB.1,1.0\n")
else:
    sys.exit(2)
"""

MOSDEPTH_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "mosdepth"), "a").write(" ".join(args) + "\n")
if os.environ.get("STUB_MOSDEPTH_FAIL") == "1":
    sys.exit(2)
if os.environ.get("STUB_MOSDEPTH_REQUIRE_UPSTREAM") == "1":
    if "--fast-mode" not in args:
        sys.exit(3)
    if "--thresholds" in args and "0,1,10,50,100,500" not in args:
        sys.exit(4)
    if "--use-median" in args and "--thresholds" not in args:
        sys.exit(5)
prefix = args[-2]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
files = [
    prefix + ".mosdepth.global.dist.txt",
    prefix + ".mosdepth.summary.txt",
    prefix + ".per-base.bed.gz",
    prefix + ".regions.bed.gz",
]
if "--thresholds" in args:
    files.append(prefix + ".thresholds.bed.gz")
omit = os.environ.get("STUB_MOSDEPTH_OMIT", "")
empty = os.environ.get("STUB_MOSDEPTH_EMPTY") == "1"
for path in files:
    if os.path.basename(path) == omit:
        continue
    if empty:
        open(path, "w").close()
    elif path.endswith(".gz"):
        open(path, "wb").write(gzip.compress(b"chr1\t1\t10\tamp1\t5\n"))
    else:
        open(path, "w").write("x\n")
"""

RSCRIPT_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
def opt(name):
    return args[args.index(name) + 1] if name in args else None
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "rscript"), "a").write(" ".join(args) + "\n")
mode = os.environ.get("STUB_RSCRIPT_MODE", "success")
if mode == "fail":
    sys.exit(3)
files = [p for p in (opt("--input_files") or "").split(",") if p]
outdir = opt("--output_dir")
suffix = opt("--output_suffix")
in_suffix = opt("--input_suffix") or ".regions.bed.gz"
os.makedirs(outdir, exist_ok=True)
if mode == "empty":
    open(os.path.join(outdir, "all_samples." + suffix + ".coverage.tsv"), "w").close()
    sys.exit(0)
samples = []
for path in files:
    base_name = os.path.basename(path)
    sample = base_name[:-len(in_suffix)] if base_name.endswith(in_suffix) else base_name
    samples.append(sample)
    rows = ["chrom\tstart\tend\tregion\tcoverage\tsample\n"]
    rows.append("chr1\t1\t10\tamp1\t5\t" + sample + "\n")
    rows.append("chr1\t11\t20\tamp2\t7\t" + sample + "\n")
    open(os.path.join(outdir, sample + "." + suffix + ".coverage.tsv"), "w").writelines(rows)
    open(os.path.join(outdir, sample + "." + suffix + ".coverage.pdf"), "w").write("%PDF-1.4\n")
agg = ["chrom\tstart\tend\tregion\tcoverage\tsample\n"]
for sample in samples:
    agg.append("chr1\t1\t10\tamp1\t5\t" + sample + "\n")
open(os.path.join(outdir, "all_samples." + suffix + ".coverage.tsv"), "w").writelines(agg)
if len(files) > 1:
    open(os.path.join(outdir, "all_samples." + suffix + ".heatmap.tsv"), "w").write(
        "sample\tamp1\tamp2\n" + "".join(s + "\t5\t7\n" for s in samples))
    open(os.path.join(outdir, "all_samples." + suffix + ".heatmap.pdf"), "w").write("%PDF-1.4\n")
if mode == "fail_after_coverage":
    sys.exit(4)
"""

NEXTCLADE_STUB = r"""
import os, sys
args = sys.argv[1:]
if os.environ.get("STUB_NEXTCLADE_FAIL") == "1":
    sys.exit(2)
if len(args) < 2 or args[0] != "dataset" or args[1] != "get":
    sys.exit(2)
out = args[args.index("--output-dir") + 1]
os.makedirs(out, exist_ok=True)
open(os.path.join(out, "genome.fasta"), "w").write(">g\nACGTACGT\n")
open(os.path.join(out, "pathogen.json"), "w").write("{}\n")
""" + "\n"


def run_custom_shell(wd, shell, env_extra=None, timeout=60):
    script = wd.root / "_custom_g2_shell.sh"
    script.write_text(shell)
    env = wd.env.copy()
    env["TMPDIR"] = str(wd.root / "tmp")
    if env_extra:
        env.update({k: str(v) for k, v in env_extra.items()})
    return subprocess.run(
        ["bash", str(script)], cwd=wd.root, env=env,
        capture_output=True, text=True, timeout=timeout,
    )


class G2Base(unittest.TestCase):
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


class FreyjaAuditTests(G2Base):
    HEADER = (
        "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\t"
        "ALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\tGFF_FEATURE\tREF_CODON\t"
        "REF_AA\tALT_CODON\tALT_AA\tPOS_AA"
    )

    def _setup(self, wd):
        self.markers = wd.root / "markers"
        self.markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(self.markers)
        row_pass = "\t".join(["x"] * 12 + ["0.01", "TRUE", "CDS", "AAA", "K", "ATA", "I", "5"])
        row_fail = "\t".join(["x"] * 12 + ["0.99", "FALSE", "CDS", "AAA", "K", "ATA", "I", "5"])
        wd.write("variants/freyja/variants/S1.variants.tsv",
                 self.HEADER + "\n" + row_pass + "\n" + row_fail + "\n")
        wd.write("variants/freyja/variants/S1.depth.tsv", "depth\n1\n")
        wd.write("reference/freyja_db/usher_barcodes.feather", "x")
        wd.write("reference/freyja_db/curated_lineages.json", "{}\n")

    def test_pass_column_14_drives_all_four_rules(self):
        for rule in ("freyja_demix", "freyja_boot", "freyja_demix_updated", "freyja_boot_updated"):
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("demix" if "demix" in rule else "boot",
                              (self.markers / "freyja").read_text())
                for out in outputs:
                    self.assertTrue((wd.root / out).exists(), out)
                self.assertGreater((wd.root / outputs[0]).stat().st_size, 0)

    def test_boot_real_freyja_filenames(self):
        for rule in ("freyja_boot", "freyja_boot_updated"):
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(wd.exists(outputs[0]))
                self.assertIn("lineage,abundance", wd.read(outputs[0]))
                self.assertIn("lineage,abundance", wd.read(outputs[1]))
                self.assertIn("--output_base", (self.markers / "freyja").read_text())

    def test_mutation_old_pass_column_fails_to_invoke_freyja(self):
        wd = self.new_wd(("freyja", FREYJA_STUB))
        self._setup(wd)
        shell, _, outputs, _ = wd.expand("freyja_demix")
        mut = shell.replace('$14 == "TRUE"', '$13 == "TRUE"', 1)
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertFalse((self.markers / "freyja").exists(), "old column mutation invoked Freyja")
        self.assertIn("lineage\tabundance", wd.read(outputs[0]))
        self.assertEqual(len(wd.read(outputs[0]).splitlines()), 1)

    def test_mutation_old_boot_filename_fails(self):
        wd = self.new_wd(("freyja", FREYJA_STUB))
        self._setup(wd)
        shell, _, outputs, _ = wd.expand("freyja_boot")
        mut = shell.replace("boot_lineages.csv", "boot.lineages.csv", 1)
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertNotEqual(proc.returncode, 0, "old boot filename mutation unexpectedly succeeded")
        for out in outputs:
            self.assertFalse((wd.root / out).exists(), out)


class NanoporeMosdepthAuditTests(G2Base):
    def _seed(self, wd):
        self.markers = wd.root / "markers"
        self.markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(self.markers)
        wd.write("variants/artic_minion/S1.primertrimmed.rg.sorted.bam", "BAM\n")
        wd.write("variants/artic_minion/S1.primertrimmed.rg.sorted.bam.bai", "BAI\n")
        wd.write("reference/primers.collapsed.bed", "chr1\t1\t10\tamp1\n")

    def test_amplicon_outputs_and_flags(self):
        wd = self.new_wd(("mosdepth", MOSDEPTH_STUB))
        self._seed(wd)
        wd.env["STUB_MOSDEPTH_REQUIRE_UPSTREAM"] = "1"
        proc, _, outputs = wd.run_rule("mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for out in outputs:
            self.assertTrue((wd.root / out).exists(), out)
            self.assertGreater((wd.root / out).stat().st_size, 0)
        args = (self.markers / "mosdepth").read_text()
        self.assertIn("--fast-mode --use-median --thresholds 0,1,10,50,100,500", args)
        self.assertIn("--by reference/primers.collapsed.bed", args)

    def test_amplicon_failure_and_missing_output_clear_stale(self):
        for mode in ("fail", "omit", "empty"):
            with self.subTest(mode=mode):
                wd = self.new_wd(("mosdepth", MOSDEPTH_STUB))
                self._seed(wd)
                wd.write("variants/mosdepth/S1.amplicon.thresholds.bed.gz", "STALE")
                wd.write("variants/mosdepth/S1.amplicon.regions.bed.gz", "STALE")
                if mode == "fail":
                    wd.env["STUB_MOSDEPTH_FAIL"] = "1"
                elif mode == "omit":
                    wd.env["STUB_MOSDEPTH_OMIT"] = "S1.amplicon.thresholds.bed.gz"
                else:
                    wd.env["STUB_MOSDEPTH_EMPTY"] = "1"
                proc, _, outputs = wd.run_rule("mosdepth_amplicon_nanopore")
                self.assertNotEqual(proc.returncode, 0, mode)
                for out in outputs:
                    self.assertFalse((wd.root / out).exists(), out)

    def test_old_flags_mutation_rejected(self):
        wd = self.new_wd(("mosdepth", MOSDEPTH_STUB))
        self._seed(wd)
        wd.env["STUB_MOSDEPTH_REQUIRE_UPSTREAM"] = "1"
        shell, _, _, _ = wd.expand("mosdepth_amplicon_nanopore")
        mut = shell.replace("--fast-mode --use-median --thresholds 0,1,10,50,100,500", "")
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertNotEqual(proc.returncode, 0, "old mosdepth flags mutation accepted")

    def test_genome_outputs_and_flags(self):
        wd = self.new_wd(("mosdepth", MOSDEPTH_STUB))
        self._seed(wd)
        proc, _, outputs = wd.run_rule("mosdepth_genome_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for out in outputs:
            self.assertTrue((wd.root / out).exists(), out)
        self.assertIn("--fast-mode --by 200", (self.markers / "mosdepth").read_text())


class MosdepthPlotAuditTests(G2Base):
    def _seed_beds(self, wd, subdir, suffix, samples=("S1", "S2")):
        for sample in samples:
            wd.write(f"variants/bowtie2/mosdepth/{subdir}/{sample}.regions.bed.gz",
                     "chr1\t1\t10\tamp1\t5\n")

    def test_illumina_plots_require_real_outputs(self):
        for rule, subdir, suffix in (
            ("plot_mosdepth_genome", "genome", "mosdepth_genome"),
            ("plot_mosdepth_amplicon", "amplicon", "mosdepth_amplicon"),
        ):
            with self.subTest(rule=rule):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                self._seed_beds(wd, subdir, suffix)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out in outputs:
                    self.assertTrue((wd.root / out).exists(), out)
                # failure must not leave stale declared outputs
                wd.env["STUB_RSCRIPT_MODE"] = "fail"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                for out in outputs:
                    self.assertFalse((wd.root / out).exists(), out)
                # zero-byte R output must also fail closed
                wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
                self._seed_beds(wd2, subdir, suffix)
                wd2.env["STUB_RSCRIPT_MODE"] = "empty"
                proc, _, outputs = wd2.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                for out in outputs:
                    self.assertFalse((wd2.root / out).exists(), out)

    def test_single_sample_plot_keeps_sentinel_only_after_success(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd, "amplicon", "mosdepth_amplicon", samples=("S1",))
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for out in outputs:
            self.assertTrue((wd.root / out).exists(), out)
            self.assertGreater((wd.root / out).stat().st_size, 0)

    def test_nanopore_amplicon_plot_outputs_and_failure(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        for s in ("S1", "S2"):
            wd.write(f"variants/mosdepth/{s}.amplicon.regions.bed.gz", "chr1\t1\t10\tamp1\t5\n")
        wd.write("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv", "STALE")
        wd.write("variants/mosdepth/amplicon/stale.txt", "STALE")
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0]))
        self.assertIn("sample\tamp1\tamp2", wd.read(outputs[0]))
        for name in ("all_samples.amplicon.coverage.tsv", "all_samples.amplicon.heatmap.tsv",
                     "all_samples.amplicon.heatmap.pdf", "S1.amplicon.coverage.tsv",
                     "S2.amplicon.coverage.tsv", "S1.amplicon.coverage.pdf"):
            self.assertTrue(wd.exists("variants/mosdepth/amplicon/" + name), name)
        self.assertFalse(wd.exists("variants/mosdepth/amplicon/stale.txt"))
        wd.env["STUB_RSCRIPT_MODE"] = "fail"
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outputs[0]))
        self.assertFalse(wd.exists(outputs[1]))

    def test_nanopore_single_sample_amplicon_matrix(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        wd.write("variants/mosdepth/S1.amplicon.regions.bed.gz", "chr1\t1\t10\tamp1\t5\n")
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("sample\tamp1\tamp2", wd.read(outputs[0]))
        row = wd.read(outputs[0]).splitlines()[1].split("\t")
        self.assertEqual(row[0], "S1")
        self.assertAlmostEqual(float(row[1]), 0.778151, places=5)
        self.assertAlmostEqual(float(row[2]), 0.903090, places=5)

    def test_nanopore_genome_plot_outputs(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        for s in ("S1", "S2"):
            wd.write(f"variants/mosdepth/{s}.reference.regions.bed.gz", "chr1\t1\t10\tamp1\t5\n")
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0] + "/all_samples.reference.coverage.tsv"))
        self.assertTrue(wd.exists(outputs[0] + "/all_samples.reference.heatmap.tsv"))


class NextcladeAuditTests(G2Base):
    def test_local_dataset_copy_replaces_stale_and_fails_closed(self):
        wd = self.new_wd(("nextclade", NEXTCLADE_STUB))
        wd.write("staged_a/genome.fasta", ">a\nACGT\n")
        wd.write("staged_b/genome.fasta", ">b\nTTTT\n")
        wd.write("reference/nextclade_db/old.txt", "STALE")
        proc, _, outputs = wd.run_rule("get_nextclade_dataset",
                                       config={"nextclade_dataset": "staged_a"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0] + "/genome.fasta"))
        self.assertFalse(wd.exists(outputs[0] + "/old.txt"))
        proc, _, outputs = wd.run_rule("get_nextclade_dataset",
                                       config={"nextclade_dataset": "staged_b"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn(">b", wd.read(outputs[0] + "/genome.fasta"))
        self.assertFalse(wd.exists(outputs[0] + "/genome.fasta.old"))
        # missing local dataset clears the previous published output and fails
        proc, _, outputs = wd.run_rule("get_nextclade_dataset",
                                       config={"nextclade_dataset": "missing_dir"})
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outputs[0]))

    def test_download_branch_and_failure(self):
        wd = self.new_wd(("nextclade", NEXTCLADE_STUB))
        wd.write("reference/nextclade_db/old.txt", "STALE")
        proc, _, outputs = wd.run_rule("get_nextclade_dataset")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0] + "/genome.fasta"))
        self.assertFalse(wd.exists(outputs[0] + "/old.txt"))
        wd.env["STUB_NEXTCLADE_FAIL"] = "1"
        proc, _, outputs = wd.run_rule("get_nextclade_dataset")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outputs[0]))


if __name__ == "__main__":
    unittest.main()
