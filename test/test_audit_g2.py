"""Executed G2 scientific-audit regression tests (stubs/units, offline)."""
import gzip
import os
import shutil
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
malformed = os.environ.get("STUB_FREYJA_MALFORMED") == "1"
if args and args[0] == "demix":
    out = opt("--output")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    if malformed:
        open(out, "w").write("lineage\tabundance\nB.1\t1.0\n")
    else:
        # Freyja 2.0.1 demix TSV: index header line + summarized/lineages/
        # abundances/resid/coverage rows.
        open(out, "w").write(
            "\t%s\n"
            "summarized\t[('B.1', 1.0)]\n"
            "lineages\tB.1\n"
            "abundances\t1.00000000\n"
            "resid\t0.0\n"
            "coverage\t100.0\n" % args[-2])
elif args and args[0] == "boot":
    base = opt("--output_base")
    os.makedirs(os.path.dirname(base), exist_ok=True)
    if malformed:
        csv = "lineage,abundance\nB.1,1.0\n"
    else:
        # Freyja 2.0.1 boot CSVs: empty leading header cell + quantile rows.
        csv = ",B.1\n0.025,1.0\n0.5,1.0\n0.975,1.0\n"
    open(base + "_lineages.csv", "w").write(csv)
    open(base + "_summarized.csv", "w").write(csv)
    pdf = "%PDF-1.4\n1 0 obj\n<<>>\nendobj\ntrailer\n<<>>\n%%EOF\n"
    open(base + "_lineages.pdf", "w").write(pdf)
    open(base + "_summarized.pdf", "w").write(pdf)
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
by = args[args.index("--by") + 1] if "--by" in args else None
# mosdepth --by <window> writes 4-column regions (chrom start end mean);
# --by <bed with names> writes 5-column regions (chrom start end name mean).
region_line = b"chr1\t1\t10\t5\n" if (by and by.isdigit()) else b"chr1\t1\t10\tamp1\t5\n"
for path in files:
    if os.path.basename(path) == omit:
        continue
    if empty:
        open(path, "w").close()
    elif path.endswith(".gz"):
        open(path, "wb").write(gzip.compress(region_line))
    else:
        open(path, "w").write("x\n")
"""

RSCRIPT_STUB = r"""
import gzip, math, os, sys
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

def read_rows(path):
    if open(path, "rb").read(2) == b"\x1f\x8b":
        with gzip.open(path, "rt") as fh:
            return [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    with open(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh if line.strip()]

def width_after_drop6(rows):
    # Upstream plot_mosdepth_regions.r: read.delim(...)[, -6] then cbind(sample).
    nf = len(rows[0]) if rows else 0
    return nf - 1 if nf >= 6 else nf

first_rows = read_rows(files[0]) if files else []
eff = width_after_drop6(first_rows)
# Upstream ncol(dat)==6 happens for 5-column named (amplicon) regions;
# 4-column mosdepth --by 200 genome regions stay at 5 combined columns.
amplicon_shape = (eff + 1 == 6)
header = (["chrom", "start", "end", "region", "coverage", "sample"]
          if amplicon_shape else ["chrom", "start", "end", "coverage", "sample"])
samples = []
per_sample = {}
for path in files:
    base_name = os.path.basename(path)
    sample = base_name[:-len(in_suffix)] if base_name.endswith(in_suffix) else base_name
    samples.append(sample)
    rows = read_rows(path)
    out_rows = []
    for cols in rows:
        if amplicon_shape:
            chrom, start, end, region, cov = (cols + ["", "", "", "", ""])[:5]
            out_rows.append([chrom, start, end, region, cov, sample])
        else:
            chrom, start, end, cov = (cols + ["", "", "", ""])[:4]
            out_rows.append([chrom, start, end, cov, sample])
    per_sample[sample] = out_rows
    open(os.path.join(outdir, sample + "." + suffix + ".coverage.tsv"), "w").write(
        "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in out_rows))
    if os.environ.get("STUB_RSCRIPT_OMIT_PDF") != sample:
        open(os.path.join(outdir, sample + "." + suffix + ".coverage.pdf"), "w").write("%PDF-1.4\n")
agg_rows = [row for sample in samples for row in per_sample[sample]]
open(os.path.join(outdir, "all_samples." + suffix + ".coverage.tsv"), "w").write(
    "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in agg_rows))
if amplicon_shape and len(files) > 1 and os.environ.get("STUB_RSCRIPT_OMIT_HEATMAP") != "1":
    regions = []
    for cols in first_rows:
        if cols[3] not in regions:
            regions.append(cols[3])
    lines = ["sample\t" + "\t".join(regions)]
    for sample in samples:
        vals = {row[3]: float(row[4]) for row in per_sample[sample]}
        lines.append(sample + "\t" + "\t".join(
            "%.6g" % (math.log10(vals.get(r, 0.0) + 1.0)) for r in regions))
    open(os.path.join(outdir, "all_samples." + suffix + ".heatmap.tsv"), "w").write(
        "\n".join(lines) + "\n")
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
    # Real iVar rows carry numeric POS/ALT_FREQ and a PASS flag; Freyja reads
    # ALT_FREQ of every row and ignores PASS. Mutation keys are REF+POS+ALT.
    PASS_ROW = ("NC_045512.2\t5941\tG\tT\t27\t9\t34\t2\t1\t36\t0.0740741\t"
                "29\t0.01\tTRUE\tNA\tNA\tNA\tNA\tNA\tNA")
    FAIL_ROW = ("NC_045512.2\t241\tC\tT\t27\t9\t34\t1\t0\t36\t0.0357143\t"
                "28\t0.5\tFALSE\tNA\tNA\tNA\tNA\tNA\tNA")
    ALL_RULES = ("freyja_demix", "freyja_boot", "freyja_demix_updated",
                 "freyja_boot_updated")

    def _setup(self, wd):
        self.markers = wd.root / "markers"
        self.markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(self.markers)
        wd.write("variants/freyja/variants/S1.variants.tsv",
                 self.HEADER + "\n" + self.PASS_ROW + "\n" + self.FAIL_ROW + "\n")
        wd.write("variants/freyja/variants/S1.depth.tsv", "depth\n1\n")
        wd.write("reference/freyja_barcodes.csv",
                 ",G5941T,T326C\nB.1.1.7,1.0,0.0\n")
        wd.write("reference/freyja_lineages.json",
                 '[{"name": "B.1.1.7", "pango_descendants": ["B.1.1.7"], '
                 '"who_name": "Alpha"}]\n')
        wd.write("reference/freyja_db/usher_barcodes.feather", "x")
        wd.write("reference/freyja_db/curated_lineages.json", "{}\n")

    def test_usable_variant_rows_run_all_four_rules(self):
        for rule in self.ALL_RULES:
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("demix" if "demix" in rule else "boot",
                              (self.markers / "freyja").read_text())
                for out in outputs:
                    self.assertTrue((wd.root / out).exists(), out)
                    self.assertGreater((wd.root / out).stat().st_size, 0)
                if "demix" in rule:
                    body = wd.read(outputs[0])
                    self.assertIn("lineages\tB.1\n", body)
                    self.assertIn("abundances\t1.00000000\n", body)
                else:
                    self.assertEqual(len(outputs), 4)
                    for csv in outputs[:2]:
                        body = wd.read(csv)
                        self.assertTrue(body.startswith(",B.1\n"), body)
                        self.assertIn("\n0.5,1.0\n", body)
                    for pdf in outputs[2:]:
                        self.assertTrue(pdf.endswith(".pdf"), pdf)
                        self.assertTrue((wd.root / pdf).read_text().startswith("%PDF-"))

    def test_boot_real_freyja_filenames(self):
        for rule in ("freyja_boot", "freyja_boot_updated"):
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(wd.exists(outputs[0]))
                self.assertIn(",B.1", wd.read(outputs[0]))
                self.assertIn(",B.1", wd.read(outputs[1]))
                self.assertIn("--output_base", (self.markers / "freyja").read_text())

    def test_all_false_pass_rows_are_processed(self):
        # Live iVar output can have PASS=FALSE on every row; Freyja ignores
        # PASS, so these samples must still run (regression for the bench
        # failure where a PASS==TRUE gate rejected a real fixture).
        fail_g5941t = self.PASS_ROW.replace("\tTRUE\t", "\tFALSE\t", 1)
        self.assertIn("\tFALSE\t", fail_g5941t)
        for rule in self.ALL_RULES:
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                wd.write("variants/freyja/variants/S1.variants.tsv",
                         self.HEADER + "\n" + fail_g5941t + "\n" + self.FAIL_ROW + "\n")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertIn("demix" if "demix" in rule else "boot",
                              (self.markers / "freyja").read_text())
                for out in outputs:
                    self.assertTrue(wd.exists(out), out)

    def test_zero_usable_rows_fail_closed_all_four_rules(self):
        cases = {
            "header_only": self.HEADER + "\n",
            "nonnumeric_rows": (self.HEADER + "\n" +
                                "\t".join(["x"] * 20) + "\n"),
        }
        for rule in self.ALL_RULES:
            for label, tsv in cases.items():
                with self.subTest(rule=rule, case=label):
                    wd = self.new_wd(("freyja", FREYJA_STUB))
                    self._setup(wd)
                    wd.write("variants/freyja/variants/S1.variants.tsv", tsv)
                    shell, _, outputs, _ = wd.expand(rule)
                    for out in outputs:
                        wd.write(out, "STALE\n")
                    proc = run_custom_shell(wd, shell)
                    self.assertNotEqual(proc.returncode, 0, (rule, label))
                    self.assertFalse((self.markers / "freyja").exists(),
                                     (rule, label))
                    for out in outputs:
                        self.assertFalse(wd.exists(out), (rule, label, out))

    def test_no_barcode_overlap_fails_closed_csv_rules(self):
        for rule in ("freyja_demix", "freyja_boot"):
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                wd.write("reference/no_overlap_barcodes.csv",
                         ",A100G,C999T\nB.1.1.7,1.0,0.0\n")
                shell, _, outputs, _ = wd.expand(
                    rule, config={"freyja_barcodes": "reference/no_overlap_barcodes.csv"})
                for out in outputs:
                    wd.write(out, "STALE\n")
                proc = run_custom_shell(wd, shell)
                self.assertNotEqual(proc.returncode, 0, rule)
                self.assertFalse((self.markers / "freyja").exists(), rule)
                for out in outputs:
                    self.assertFalse(wd.exists(out), (rule, out))

    def test_malformed_demix_and_boot_outputs_fail_closed(self):
        for rule in self.ALL_RULES:
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                wd.env["STUB_FREYJA_MALFORMED"] = "1"
                shell, _, outputs, _ = wd.expand(rule)
                for out in outputs:
                    wd.write(out, "STALE\n")
                proc = run_custom_shell(wd, shell)
                self.assertNotEqual(proc.returncode, 0, rule)
                for out in outputs:
                    self.assertFalse(wd.exists(out), (rule, out))

    def test_mutation_data_row_and_overlap_guards_are_load_bearing(self):
        for rule in self.ALL_RULES:
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                wd.write("variants/freyja/variants/S1.variants.tsv",
                         self.HEADER + "\n")
                shell, _, outputs, _ = wd.expand(rule)
                mut = shell.replace('if [ "$n_rows" -eq 0 ]; then',
                                    'if false; then', 1)
                self.assertNotEqual(mut, shell)
                if "updated" not in rule:
                    mut2 = mut.replace('if [ "$n_match" -eq 0 ]; then',
                                       'if false; then', 1)
                    self.assertNotEqual(mut2, mut)
                    mut = mut2
                proc = run_custom_shell(wd, mut)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(self.markers.joinpath("freyja").exists())
                for out in outputs:
                    self.assertTrue(wd.exists(out), (rule, out))

    def test_mutation_output_shape_guards_are_load_bearing(self):
        for rule in self.ALL_RULES:
            with self.subTest(rule=rule):
                wd = self.new_wd(("freyja", FREYJA_STUB))
                self._setup(wd)
                wd.env["STUB_FREYJA_MALFORMED"] = "1"
                shell, _, outputs, _ = wd.expand(rule)
                if "demix" in rule:
                    anchor = "END { exit !(!bad && nl > 0 && nab == nl) }"
                    replacement = "END { exit 0 }"
                else:
                    anchor = "END { exit !(!bad && rows > 0) }"
                    replacement = "END { exit 0 }"
                mut = shell.replace(anchor, replacement, 1)
                self.assertNotEqual(mut, shell)
                proc = run_custom_shell(wd, mut)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                for out in outputs:
                    self.assertTrue(wd.exists(out), (rule, out))

    def test_mutation_old_boot_filename_fails(self):
        wd = self.new_wd(("freyja", FREYJA_STUB))
        self._setup(wd)
        shell, _, outputs, _ = wd.expand("freyja_boot")
        mut = shell.replace('$tmp/S1_lineages.csv', '$tmp/S1.lineages.csv', 1)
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


GENOME_BED_ROWS = "chr1\t1\t200\t5\nchr1\t201\t400\t7\n"
AMPLICON_BED_ROWS = "chr1\t1\t10\tamp1\t5\nchr1\t11\t20\tamp2\t7\n"


def write_gz(root, rel, text):
    p = Path(root) / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(gzip.compress(text.encode()))
    return p


class MosdepthPlotAuditTests(G2Base):
    def _seed_beds(self, wd, subdir, samples=("S1", "S2"), rows=None, mapped=5000):
        if rows is None:
            rows = AMPLICON_BED_ROWS if subdir == "amplicon" else GENOME_BED_ROWS
        for sample in samples:
            # upstream mosdepth prefix {sample}:
            # {sample}.regions.bed.gz + {sample}.mosdepth.summary.txt
            write_gz(wd.root,
                     f"variants/bowtie2/mosdepth/_work/{subdir}/{sample}.regions.bed.gz",
                     rows)
            wd.write(
                f"variants/bowtie2/mosdepth/_work/{subdir}/{sample}.mosdepth.summary.txt",
                "chrom\tlength\tbases\tmean\tmin\tmax\n"
                "chr1\t400\t400\t5\t0\t5\n")
            wd.write(f"variants/bowtie2/samtools_stats/{sample}.sorted.bam.flagstat",
                     f"{mapped} + 0 mapped (100.00% : N/A)\n")

    def _illumina_out(self, subdir):
        return f"variants/bowtie2/mosdepth/{subdir}"

    def test_illumina_genome_multisample_4col_no_heatmap_sentinel(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers = wd.root / "markers"
        markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(markers)
        self._seed_beds(wd, "genome")
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(outputs, [self._illumina_out("genome")])
        outdir = self._illumina_out("genome")
        self.assertTrue((markers / "rscript").exists(), "Rscript was not invoked")
        rargs = (markers / "rscript").read_text()
        self.assertIn("S1.regions.bed.gz", rargs)
        self.assertIn("S2.regions.bed.gz", rargs)
        self.assertIn("--input_suffix .regions.bed.gz", rargs)
        self.assertIn("--output_suffix mosdepth", rargs)
        cov = wd.read(outdir + "/all_samples.mosdepth.coverage.tsv")
        self.assertTrue(cov.startswith("chrom\tstart\tend\tcoverage\tsample\n"), cov)
        self.assertIn("chr1\t1\t200\t5\tS1", cov)
        self.assertIn("chr1\t201\t400\t7\tS2", cov)
        for s in ("S1", "S2"):
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.coverage.tsv"))
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.coverage.pdf"))
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.summary.txt"))
        self.assertFalse(wd.exists(outdir + "/all_samples.mosdepth.heatmap.tsv"))
        self.assertFalse(wd.exists(outdir + "/all_samples.mosdepth.heatmap.pdf"))
        self.assertFalse(wd.exists(outdir + "/NO_INPUTS.txt"))

    def test_illumina_amplicon_multisample_5col_requires_heatmap(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers = wd.root / "markers"
        markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(markers)
        self._seed_beds(wd, "amplicon")
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        outdir = self._illumina_out("amplicon")
        self.assertTrue((markers / "rscript").exists())
        self.assertIn("--output_suffix mosdepth", (markers / "rscript").read_text())
        self.assertTrue(wd.read(outdir + "/all_samples.mosdepth.coverage.tsv").startswith(
            "chrom\tstart\tend\tregion\tcoverage\tsample\n"))
        self.assertIn("chr1\t1\t10\tamp1\t5\tS1",
                      wd.read(outdir + "/all_samples.mosdepth.coverage.tsv"))
        ht = wd.read(outdir + "/all_samples.mosdepth.heatmap.tsv")
        self.assertIn("sample\tamp1\tamp2", ht)
        self.assertIn("S1\t0.778151\t0.90309", ht)
        self.assertTrue(wd.exists(outdir + "/all_samples.mosdepth.heatmap.pdf"))
        wd.env["STUB_RSCRIPT_OMIT_HEATMAP"] = "1"
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outdir))

    def test_illumina_fail_and_empty_outputs_fail_closed(self):
        for rule, subdir in (("plot_mosdepth_genome", "genome"),
                             ("plot_mosdepth_amplicon", "amplicon")):
            with self.subTest(rule=rule):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                self._seed_beds(wd, subdir)
                wd.env["STUB_RSCRIPT_MODE"] = "fail"
                proc, _, outputs = wd.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(wd.exists(self._illumina_out(subdir)))
                wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
                self._seed_beds(wd2, subdir)
                wd2.env["STUB_RSCRIPT_MODE"] = "empty"
                proc, _, outputs = wd2.run_rule(rule)
                self.assertNotEqual(proc.returncode, 0)
                self.assertFalse(wd2.exists(self._illumina_out(subdir)))

    def test_genome_still_validates_per_sample_outputs(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd, "genome")
        wd.env["STUB_RSCRIPT_OMIT_PDF"] = "S2"
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(self._illumina_out("genome")))

    def test_illumina_plot_filters_unselected_and_gate_failed_samples(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd, "genome", samples=("S1",), mapped=5000)
        self._seed_beds(wd, "genome", samples=("S2",), mapped=0)
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        cov = wd.read(self._illumina_out("genome") + "/all_samples.mosdepth.coverage.tsv")
        self.assertIn("\tS1\n", cov)
        self.assertNotIn("\tS2\n", cov)
        wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd2, "amplicon")
        proc, _, outputs = wd2.run_rule(
            "plot_mosdepth_amplicon", config={"samples_list": "S1"})
        self.assertEqual(proc.returncode, 0, proc.stderr)
        cov2 = wd2.read(self._illumina_out("amplicon") + "/all_samples.mosdepth.coverage.tsv")
        self.assertIn("\tS1\n", cov2)
        self.assertNotIn("\tS2\n", cov2)
        # stale bed without flagstat is dropped; empty channel leaves an empty
        # output directory (no invalid-PDF/TSV sentinel) and never runs Rscript
        wd3 = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers3 = wd3.root / "markers"
        markers3.mkdir()
        wd3.env["STUB_MARKER_DIR"] = str(markers3)
        write_gz(wd3.root,
                 "variants/bowtie2/mosdepth/_work/genome/S1.regions.bed.gz",
                 GENOME_BED_ROWS)
        proc, _, outputs = wd3.run_rule("plot_mosdepth_genome")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        out3 = wd3.root / self._illumina_out("genome")
        self.assertTrue(out3.is_dir())
        self.assertEqual(list(out3.iterdir()), [])
        self.assertFalse((markers3 / "rscript").exists())

    def test_illumina_production_suffix_mutations_caught(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers = wd.root / "markers"
        markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(markers)
        self._seed_beds(wd, "genome")
        shell, _, outputs, _ = wd.expand("plot_mosdepth_genome")
        mut = shell.replace(
            'samp=$(basename "$bed" .regions.bed.gz)',
            'samp=$(basename "$bed" .mosdepth.regions.bed.gz)', 1)
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertFalse((markers / "rscript").exists(),
                         "old suffix logic unexpectedly invoked Rscript")
        out = wd.root / self._illumina_out("genome")
        self.assertTrue(out.is_dir())
        self.assertEqual(list(out.iterdir()), [])
        wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd2, "amplicon")
        shell2, _, outputs2, _ = wd2.expand("plot_mosdepth_amplicon")
        mut2 = shell2.replace(
            "--input_suffix .regions.bed.gz",
            "--input_suffix .mosdepth.regions.bed.gz", 1)
        self.assertNotEqual(mut2, shell2)
        proc2 = run_custom_shell(wd2, mut2)
        self.assertNotEqual(proc2.returncode, 0,
                            "old R suffix logic unexpectedly passed")
        self.assertFalse(wd2.exists(self._illumina_out("amplicon")))

    def test_genome_old_unconditional_heatmap_mutation_fails(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd, "genome")
        shell, _, outputs, _ = wd.expand("plot_mosdepth_genome")
        old = 'if [ "${#beds[@]}" -gt 1 ] && [ "$eff_ncol" -eq 5 ]; then'
        mut = shell.replace(old, 'if [ "${#beds[@]}" -gt 1 ]; then', 1)
        self.assertNotEqual(mut, shell)
        proc = run_custom_shell(wd, mut)
        self.assertNotEqual(
            proc.returncode, 0,
            "old unconditional multi-sample heatmap logic accepted 4-column genome input")
        self.assertFalse(wd.exists(self._illumina_out("genome")))

    def test_illumina_zero_input_sentinel(self):
        for rule, subdir in (("plot_mosdepth_genome", "genome"),
                             ("plot_mosdepth_amplicon", "amplicon")):
            with self.subTest(rule=rule):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                outdir = self._illumina_out(subdir)
                for name in ("all_samples.mosdepth.coverage.tsv",
                             "all_samples.mosdepth.heatmap.tsv",
                             "all_samples.mosdepth.heatmap.pdf",
                             "NO_INPUTS.txt"):
                    wd.write(f"{outdir}/{name}", "STALE")
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(list((wd.root / outdir).iterdir()), [])
                self.assertFalse((markers / "rscript").exists(),
                                 "Rscript must not run on an empty upstream channel")

    def test_single_sample_amplicon_plot_keeps_sentinel_after_success(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_beds(wd, "amplicon", samples=("S1",))
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        outdir = self._illumina_out("amplicon")
        self.assertTrue(wd.exists(outdir + "/S1.mosdepth.coverage.tsv"))
        self.assertTrue(wd.exists(outdir + "/S1.mosdepth.coverage.pdf"))
        self.assertFalse(wd.exists(outdir + "/all_samples.mosdepth.heatmap.pdf"))
        self.assertTrue(wd.read(outdir + "/all_samples.mosdepth.coverage.tsv").startswith(
            "chrom\tstart\tend\tregion\tcoverage\tsample"))

    def _seed_np_beds(self, wd, suffix, samples=("S1", "S2"), rows=None, mapped=5000,
                      reads=20):
        if rows is None:
            rows = AMPLICON_BED_ROWS if suffix == "amplicon" else GENOME_BED_ROWS
        for sample in samples:
            write_gz(wd.root, f"variants/mosdepth/{sample}.{suffix}.regions.bed.gz", rows)
            wd.write(
                f"variants/bowtie2/samtools_stats/{sample}.mapped.sorted.bam.flagstat",
                f"{mapped} + 0 mapped (100.00% : N/A)\n")
            fastq = "@r\nACGTACGT\n+\nIIIIIIII\n" * reads
            write_gz(wd.root, f"fastq/{sample}.fastq.gz", fastq)

    def _assert_outputs_nonempty(self, wd, outputs):
        for out in outputs:
            p = wd.root / out
            self.assertTrue(p.exists(), out)
            if p.is_file():
                self.assertGreater(p.stat().st_size, 0, out)
            else:
                self.assertTrue(any(p.rglob("*")), out)

    def test_nanopore_amplicon_plot_outputs_and_failure(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd, "amplicon")
        wd.write("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv", "STALE")
        wd.write("variants/mosdepth/amplicon/stale.txt", "STALE")
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self._assert_outputs_nonempty(wd, outputs)
        self.assertIn("sample\tamp1\tamp2", wd.read(outputs[0]))
        for name in ("all_samples.amplicon.coverage.tsv", "all_samples.amplicon.heatmap.tsv",
                     "all_samples.amplicon.heatmap.pdf", "S1.amplicon.coverage.tsv",
                     "S2.amplicon.coverage.tsv", "S1.amplicon.coverage.pdf",
                     "S2.amplicon.coverage.pdf"):
            self.assertTrue(wd.exists("variants/mosdepth/amplicon/" + name), name)
        self.assertFalse(wd.exists("variants/mosdepth/amplicon/stale.txt"))
        wd.env["STUB_RSCRIPT_MODE"] = "fail"
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outputs[0]))
        self.assertFalse(wd.exists(outputs[1]))

    def test_nanopore_amplicon_multisample_missing_heatmap_fails(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd, "amplicon")
        wd.env["STUB_RSCRIPT_OMIT_HEATMAP"] = "1"
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd.exists(outputs[0]))
        self.assertFalse(wd.exists(outputs[1]))

    def test_nanopore_single_sample_amplicon_matrix(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd, "amplicon", samples=("S1",))
        proc, _, outputs = wd.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("sample\tamp1\tamp2", wd.read(outputs[0]))
        row = wd.read(outputs[0]).splitlines()[1].split("\t")
        self.assertEqual(row[0], "S1")
        self.assertAlmostEqual(float(row[1]), 0.778151, places=5)
        self.assertAlmostEqual(float(row[2]), 0.903090, places=5)
        self.assertTrue(wd.exists(outputs[1] + "/all_samples.amplicon.heatmap.tsv"))

    def test_nanopore_genome_multisample_4col_no_heatmap_sentinel(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd, "reference")
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        outdir = outputs[0]
        cov = wd.read(outdir + "/all_samples.reference.coverage.tsv")
        self.assertTrue(cov.startswith("chrom\tstart\tend\tcoverage\tsample\n"), cov)
        self.assertIn("chr1\t1\t200\t5\tS1", cov)
        for s in ("S1", "S2"):
            for name in (f"{s}.reference.coverage.tsv", f"{s}.reference.coverage.pdf"):
                self.assertTrue(wd.exists(outdir + "/" + name), name)
        self.assertEqual(wd.read(outdir + "/all_samples.reference.heatmap.tsv"),
                         "sample\tnote\n")
        self.assertIn("no upstream multi-sample heatmap",
                      wd.read(outdir + "/all_samples.reference.heatmap.pdf"))
        # per-sample output validation still applies when no heatmap is expected
        wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd2, "reference")
        wd2.env["STUB_RSCRIPT_OMIT_PDF"] = "S2"
        proc, _, outputs = wd2.run_rule("plot_mosdepth_genome_nanopore")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd2.exists(outputs[0]))

    def test_nanopore_genome_5col_multisample_heatmap_contract(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd, "reference", rows=AMPLICON_BED_ROWS)
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("sample\tamp1\tamp2",
                      wd.read(outputs[0] + "/all_samples.reference.heatmap.tsv"))
        wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
        self._seed_np_beds(wd2, "reference", rows=AMPLICON_BED_ROWS)
        wd2.env["STUB_RSCRIPT_OMIT_HEATMAP"] = "1"
        proc, _, outputs = wd2.run_rule("plot_mosdepth_genome_nanopore")
        self.assertNotEqual(proc.returncode, 0)
        self.assertFalse(wd2.exists(outputs[0]))

    def test_nanopore_zero_input_sentinel(self):
        wd = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers = wd.root / "markers"
        markers.mkdir()
        wd.env["STUB_MARKER_DIR"] = str(markers)
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd.exists(outputs[0] + "/NO_INPUTS.txt"))
        wd2 = self.new_wd(("Rscript", RSCRIPT_STUB))
        markers2 = wd2.root / "markers"
        markers2.mkdir()
        wd2.env["STUB_MARKER_DIR"] = str(markers2)
        proc, _, outputs = wd2.run_rule("plot_mosdepth_amplicon_nanopore")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(wd2.exists(outputs[0]))
        self.assertEqual(wd2.read(outputs[0]), "sample\n")
        self.assertTrue(wd2.exists(outputs[1] + "/NO_INPUTS.txt"))
        self.assertFalse((markers / "rscript").exists())
        self.assertFalse((markers2 / "rscript").exists())

    def _np_output_samples(self, wd, rule, outputs):
        if rule == "plot_mosdepth_genome_nanopore":
            cov = wd.read(outputs[0] + "/all_samples.reference.coverage.tsv")
            return {line.split("\t")[-1] for line in cov.splitlines()[1:] if line}
        mqc = wd.read(outputs[0])
        return {line.split("\t")[0] for line in mqc.splitlines()[1:] if line}

    def test_nanopore_plot_filters_unselected_and_gate_failed_beds(self):
        for rule, suffix in (
            ("plot_mosdepth_genome_nanopore", "reference"),
            ("plot_mosdepth_amplicon_nanopore", "amplicon"),
        ):
            with self.subTest(rule=rule, case="unselected"):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                self._seed_np_beds(wd, suffix)
                proc, _, outputs = wd.run_rule(
                    rule, config={"samples_list": "S1"})
                self.assertEqual(proc.returncode, 0, proc.stderr)
                rargs = (markers / "rscript").read_text()
                self.assertIn(f"S1.{suffix}.regions.bed.gz", rargs)
                self.assertNotIn(f"S2.{suffix}.regions.bed.gz", rargs)
                self.assertEqual(self._np_output_samples(wd, rule, outputs), {"S1"})

            with self.subTest(rule=rule, case="mapped_gate_failed"):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                self._seed_np_beds(wd, suffix, samples=("S1",), mapped=5000, reads=20)
                self._seed_np_beds(wd, suffix, samples=("S2",), mapped=0, reads=20)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                rargs = (markers / "rscript").read_text()
                self.assertIn(f"S1.{suffix}.regions.bed.gz", rargs)
                self.assertNotIn(f"S2.{suffix}.regions.bed.gz", rargs)
                self.assertEqual(self._np_output_samples(wd, rule, outputs), {"S1"})

            with self.subTest(rule=rule, case="reads_gate_failed"):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                self._seed_np_beds(wd, suffix, samples=("S1",), mapped=5000, reads=20)
                self._seed_np_beds(wd, suffix, samples=("S2",), mapped=5000, reads=5)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                rargs = (markers / "rscript").read_text()
                self.assertIn(f"S1.{suffix}.regions.bed.gz", rargs)
                self.assertNotIn(f"S2.{suffix}.regions.bed.gz", rargs)
                self.assertEqual(self._np_output_samples(wd, rule, outputs), {"S1"})

            with self.subTest(rule=rule, case="stale_all_gate_failed"):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                self._seed_np_beds(wd, suffix, mapped=0, reads=5)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertFalse((markers / "rscript").exists(),
                                 "stale gate-failed beds reached Rscript")
                if rule == "plot_mosdepth_genome_nanopore":
                    self.assertTrue(wd.exists(outputs[0] + "/NO_INPUTS.txt"))
                    self.assertFalse(
                        wd.exists(outputs[0] + "/all_samples.reference.coverage.tsv"))
                else:
                    self.assertEqual(wd.read(outputs[0]), "sample\n")
                    self.assertTrue(wd.exists(outputs[1] + "/NO_INPUTS.txt"))
                    self.assertFalse(
                        wd.exists(outputs[1] + "/S1.amplicon.coverage.tsv"))

            with self.subTest(rule=rule, case="stale_missing_evidence"):
                wd = self.new_wd(("Rscript", RSCRIPT_STUB))
                markers = wd.root / "markers"
                markers.mkdir()
                wd.env["STUB_MARKER_DIR"] = str(markers)
                for sample in ("S1", "S2"):
                    write_gz(wd.root,
                             f"variants/mosdepth/{sample}.{suffix}.regions.bed.gz",
                             GENOME_BED_ROWS if suffix == "reference" else AMPLICON_BED_ROWS)
                proc, _, outputs = wd.run_rule(rule)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertFalse((markers / "rscript").exists())
                if rule == "plot_mosdepth_genome_nanopore":
                    self.assertTrue(wd.exists(outputs[0] + "/NO_INPUTS.txt"))
                else:
                    self.assertEqual(wd.read(outputs[0]), "sample\n")
                    self.assertTrue(wd.exists(outputs[1] + "/NO_INPUTS.txt"))


REAL_R_PACKAGES = ("optparse", "ggplot2", "scales", "ComplexHeatmap", "viridis", "tidyverse")


def _real_r_available():
    if not shutil.which("Rscript"):
        return False
    pkgs = ",".join(f'"{p}"' for p in REAL_R_PACKAGES)
    expr = (f"quit(status=if (all(sapply(c({pkgs}), requireNamespace, "
            f"quietly=TRUE))) 0 else 1)")
    try:
        proc = subprocess.run(["Rscript", "-e", expr], capture_output=True, text=True,
                              timeout=60)
    except (OSError, subprocess.SubprocessError):
        return False
    return proc.returncode == 0


@unittest.skipUnless(_real_r_available(),
                     "Rscript with upstream plot_mosdepth_regions.r dependencies unavailable")
class RealRscriptPlotContractTests(unittest.TestCase):
    SCRIPT = str(Path(__file__).resolve().parent.parent / "scripts" / "plot_mosdepth_regions.r")

    def _run(self, rows_by_sample, in_suffix, out_suffix):
        td = tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        root = Path(td.name)
        inform = root / "in"
        inform.mkdir()
        files = []
        for sample, rows in rows_by_sample.items():
            p = inform / f"{sample}{in_suffix}"
            p.write_bytes(gzip.compress(rows.encode()))
            files.append(str(p))
        outdir = root / "out"
        proc = subprocess.run(
            ["Rscript", self.SCRIPT,
             "--input_files", ",".join(files),
             "--output_dir", str(outdir),
             "--output_suffix", out_suffix,
             "--input_suffix", in_suffix],
            cwd=str(root), capture_output=True, text=True, timeout=300,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr[-3000:])
        return outdir

    def test_real_script_genome_4col_never_emits_heatmap(self):
        out = self._run({"S1": GENOME_BED_ROWS, "S2": GENOME_BED_ROWS},
                        ".mosdepth.regions.bed.gz", "mosdepth_genome")
        self.assertTrue((out / "all_samples.mosdepth_genome.coverage.tsv").is_file())
        self.assertFalse((out / "all_samples.mosdepth_genome.heatmap.tsv").exists())
        self.assertFalse((out / "all_samples.mosdepth_genome.heatmap.pdf").exists())
        cov = (out / "all_samples.mosdepth_genome.coverage.tsv").read_text()
        self.assertIn("chrom\tstart\tend\tcoverage\tsample", cov)
        self.assertIn("\tS1\n", cov)
        self.assertIn("\tS2\n", cov)
        self.assertNotIn("S1.mosdepth", cov)
        for s in ("S1", "S2"):
            self.assertGreater(
                (out / f"{s}.mosdepth_genome.coverage.pdf").stat().st_size, 0)
            self.assertTrue((out / f"{s}.mosdepth_genome.coverage.tsv").is_file())

    def test_real_script_amplicon_5col_multisample_emits_heatmap(self):
        rows = {"S1": AMPLICON_BED_ROWS,
                "S2": "chr1\t1\t10\tamp1\t6\nchr1\t11\t20\tamp2\t8\n"}
        out = self._run(rows, ".mosdepth.regions.bed.gz", "mosdepth_amplicon")
        ht = out / "all_samples.mosdepth_amplicon.heatmap.tsv"
        self.assertTrue(ht.is_file())
        ht_text = ht.read_text()
        self.assertIn("sample\tamp1\tamp2", ht_text)
        self.assertIn("S1\t", ht_text)
        self.assertNotIn("S1.mosdepth", ht_text)
        self.assertGreater(
            (out / "all_samples.mosdepth_amplicon.heatmap.pdf").stat().st_size, 0)
        self.assertTrue((out / "all_samples.mosdepth_amplicon.coverage.tsv").is_file())
        for s in ("S1", "S2"):
            self.assertGreater(
                (out / f"{s}.mosdepth_amplicon.coverage.pdf").stat().st_size, 0)

    def test_real_script_single_sample_amplicon_has_no_heatmap(self):
        out = self._run({"S1": AMPLICON_BED_ROWS}, ".mosdepth.regions.bed.gz",
                        "mosdepth_amplicon")
        self.assertFalse((out / "all_samples.mosdepth_amplicon.heatmap.tsv").exists())
        self.assertTrue((out / "all_samples.mosdepth_amplicon.coverage.tsv").is_file())
        self.assertGreater(
            (out / "S1.mosdepth_amplicon.coverage.pdf").stat().st_size, 0)

    def _rule_wd(self):
        td = tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        root = Path(td.name) / "wd"
        wd = RuleWorkdir(root)
        (root / "tmp").mkdir()
        return wd

    def test_real_rscript_shell_illumina_genome_production_names(self):
        wd = self._rule_wd()
        for s in ("S1", "S2"):
            write_gz(wd.root,
                     f"variants/bowtie2/mosdepth/_work/genome/{s}.regions.bed.gz",
                     GENOME_BED_ROWS)
            wd.write(
                f"variants/bowtie2/mosdepth/_work/genome/{s}.mosdepth.summary.txt",
                "chrom\tlength\tbases\tmean\tmin\tmax\n"
                "chr1\t400\t400\t5\t0\t5\n")
            wd.write(f"variants/bowtie2/samtools_stats/{s}.sorted.bam.flagstat",
                     "5000 + 0 mapped (100.00% : N/A)\n")
        proc, _, outputs = wd.run_rule("plot_mosdepth_genome")
        self.assertEqual(proc.returncode, 0, proc.stderr[-3000:])
        outdir = "variants/bowtie2/mosdepth/genome"
        self.assertEqual(outputs, [outdir])
        cov = wd.read(outdir + "/all_samples.mosdepth.coverage.tsv")
        self.assertIn("chr1\t1\t200\t5\tS1", cov)
        self.assertIn("chr1\t201\t400\t7\tS2", cov)
        self.assertNotIn("S1.mosdepth", cov)
        for s in ("S1", "S2"):
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.coverage.tsv"))
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.coverage.pdf"))
            self.assertTrue(wd.exists(f"{outdir}/{s}.mosdepth.summary.txt"))
        self.assertFalse(wd.exists(outdir + "/all_samples.mosdepth.heatmap.tsv"))
        self.assertFalse(wd.exists(outdir + "/all_samples.mosdepth.heatmap.pdf"))
        self.assertFalse(wd.exists(outdir + "/NO_INPUTS.txt"))

    def test_real_rscript_shell_nanopore_amplicon_filters_samples(self):
        wd = self._rule_wd()
        for s in ("S1", "S2"):
            write_gz(wd.root, f"variants/mosdepth/{s}.amplicon.regions.bed.gz",
                     AMPLICON_BED_ROWS)
            wd.write(
                f"variants/bowtie2/samtools_stats/{s}.mapped.sorted.bam.flagstat",
                "5000 + 0 mapped (100.00% : N/A)\n")
            write_gz(wd.root, f"fastq/{s}.fastq.gz",
                     "@r\nACGTACGT\n+\nIIIIIIII\n" * 20)
        proc, _, outputs = wd.run_rule(
            "plot_mosdepth_amplicon_nanopore", config={"samples_list": "S1"})
        self.assertEqual(proc.returncode, 0, proc.stderr[-3000:])
        mqc = wd.read(outputs[0])
        lines = mqc.splitlines()
        self.assertEqual(lines[0], "sample\tamp1\tamp2")
        self.assertEqual({line.split("\t")[0] for line in lines[1:]}, {"S1"})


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

    def test_dataset_only_run_does_not_require_reference_genome(self):
        # The declared reference/genome.fa input is graph metadata, not read
        # by this rule; pre-staged and downloaded datasets must work even if
        # the reference is absent or empty.
        for case, config in (
            ("prestaged-missing", {"nextclade_dataset": "staged"}),
            ("prestaged-empty", {"nextclade_dataset": "staged"}),
            ("download-missing", None),
        ):
            with self.subTest(case=case):
                wd = self.new_wd(("nextclade", NEXTCLADE_STUB))
                wd.write("staged/genome.fasta", ">a\nACGT\n")
                ref = wd.root / "reference/genome.fa"
                if case.endswith("empty"):
                    ref.write_text("")
                else:
                    ref.unlink()
                proc, _, outputs = wd.run_rule(
                    "get_nextclade_dataset", config=config)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(wd.exists(outputs[0] + "/genome.fasta"))


if __name__ == "__main__":
    unittest.main()
