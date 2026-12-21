#!/usr/bin/env python3
"""Real oxo-flow engine execution tests on minimal env-less workflows.

Unlike test_rule_*.py (which run the exact production shell bodies under bash),
these tests run selected production rule blocks through the real oxo-flow
scheduler with [rules.environment] removed and deterministic boundary stubs on
PATH. They therefore exercise engine literal-glob input substitution, runtime
when gates (reads_count / regex_extract), dependency ordering and output
validation. Requires OXO (default: oxo-flow on PATH); set OXO to the binary.
"""

import csv
import gzip
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

from engine_minimal import MinimalRun

HERE = Path(__file__).resolve().parent


def fastq_gz(path, n_reads):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for i in range(n_reads):
            fh.write(f"@r{i}\nACGTACGT\n+\nIIIIIIII\n")


GENOME_BED_TEXT = "chr1\t1\t200\t5\nchr1\t201\t400\t7\n"
AMPLICON_BED_TEXT = "chr1\t1\t10\tamp1\t5\nchr1\t11\t20\tamp2\t7\n"


def write_gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()))


def show_failure(proc, label, root):
    print(f"FAIL {label}: rc={proc.returncode}", file=sys.stderr)
    for rel in sorted(Path(root, ".oxo-flow").glob("**/*.log"))[:8]:
        print(f"--- {rel}", file=sys.stderr)
        print(rel.read_text(errors="replace")[-2500:], file=sys.stderr)
    print("--- stdout", file=sys.stderr)
    print(proc.stdout[-3000:], file=sys.stderr)
    print("--- stderr", file=sys.stderr)
    print(proc.stderr[-3000:], file=sys.stderr)


def run_ok(run, wf, *args, **kwargs):
    proc = run.run_engine(wf, *args, **kwargs)
    if proc.returncode != 0:
        show_failure(proc, wf.name, run.root)
        raise AssertionError(f"engine run failed for {wf.name}: rc={proc.returncode}")
    return proc


def run_fail(run, wf, *args, **kwargs):
    proc = run.run_engine(wf, *args, **kwargs)
    if proc.returncode == 0:
        show_failure(proc, wf.name, run.root)
        raise AssertionError(f"engine run unexpectedly succeeded: {wf.name}")
    return proc


QUERY_STUB = r"""
import os, sys
args = sys.argv[1:]
if not args or args[0] != "query":
    sys.exit(2)
vcf = args[-1]
sample = os.path.basename(vcf).replace(".sorted.vcf.gz", "")
mode = os.environ.get("STUB_QUERY_MODE", "nonzero")
zero = set(filter(None, os.environ.get("STUB_ZERO_SAMPLES", "").split(",")))
bcftools_mode = os.environ.get("STUB_BCFTOOLS_MODE") == "1"
if bcftools_mode:
    print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]AD")
else:
    print("#[1]CHROM\t[2]POS\t[3]REF\t[4]ALT\t[5]FILTER\t[6]DP\t[7]REF_DP\t[8]ALT_DP")
if mode == "zero" or sample in zero:
    sys.exit(0)
if bcftools_mode:
    if sample == "S1":
        print("chr1\t100\tA\tG\tPASS\t100\t60,40")
    else:
        print("chr1\t101\tC\tT\tPASS\t99\t65,34")
elif sample == "S1":
    print("chr1\t100\tA\tG\tPASS\t100\t60\t40")
else:
    print("chr1\t101\tC\tT\tPASS\t99\t65\t34")
sys.exit(0)
"""

SNPEFF_STUB = r"""
import os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "snpEff"), "w").write("ran")
csv_path = args[args.index("-csvStats") + 1]
open(csv_path, "w").write("# snpEff csv\n")
print("##fileformat=VCFv4.2")
print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
print("chr1\t100\t.\tA\tG\t.\tPASS\tANN=G|missense_variant|MODERATE|GENE1")
"""

SNPSIFT_STUB = r"""
import os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "SnpSift"), "w").write("ran")
vcf = args[args.index("-e") + 2]
sample = os.path.basename(vcf).split(".")[0]
print("CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tHGVS_C\tHGVS_P")
if sample == "S1":
    print("chr1\t100\tA\tG\tGENE1\tmissense_variant\tc.1A>G\tp.Lys1Glu")
else:
    print("chr1\t101\tC\tT\tGENE2\tmissense_variant\tc.1C>T\tp.Pro1Leu")
"""

BGZIP_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
paths = []
skip = False
for a in args:
    if skip:
        skip = False; continue
    if a in ("-@", "-p"):
        skip = True; continue
    if not a.startswith("-") and a != "c":
        paths.append(a)
data = open(paths[0], "rb").read()
sys.stdout.buffer.write(gzip.compress(data))
"""

TABIX_STUB = r"""
import os, sys
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "tabix"), "w").write("ran")
args = [a for a in sys.argv[1:] if not a.startswith("-") and a not in ("vcf", "vcf.gz")]
p = args[-1]
open(p + ".tbi", "w").write("TBI")
"""

SAMTOOLS_STUB = r"""
import os, sys, time
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "samtools"), "a").write(" ".join(args) + "\n")
def opt(name):
    return args[args.index(name) + 1] if name in args else None
if args[0] == "quickcheck":
    sys.exit(0)
if args[0] == "view":
    if "-b" in args and "-F" in args:
        time.sleep(float(os.environ.get("STUB_VIEW_SLEEP", "0")))
        sys.stdin.buffer.read()
        out = opt("-o")
        open(out, "w").write("BAM\n")
        sys.exit(0)
    if "-c" in args:
        print(os.environ.get("STUB_MAPPED", "0"))
        sys.exit(0)
    if "-H" in args:
        print("@HD\tVN:1.6")
        sys.exit(0)
    if "-F4" in args:
        out = opt("-o")
        open(out, "w").write("BAM\n")
        sys.exit(0)
    sys.exit(3)
if args[0] == "sort":
    out = opt("-o")
    open(out, "w").write("BAM\n")
    sys.exit(0)
if args[0] == "index":
    open(args[-1] + ".bai", "w").write("BAI")
    sys.exit(0)
if args[0] == "stats":
    print("SN\traw total sequences:\t0")
    sys.exit(0)
if args[0] == "flagstat":
    print(f"{os.environ.get('STUB_FLAGSTAT_MAPPED', '0')} + 0 mapped (0.00% : N/A)")
    sys.exit(0)
if args[0] == "idxstats":
    print("*\t0\t0\t0")
    sys.exit(0)
sys.exit(4)
"""

BOWTIE2_STUB = r"""
import os, sys
if os.environ.get("STUB_BOWTIE2_FAIL") == "1":
    sys.stderr.write("bowtie2: simulated failure\n")
    sys.exit(1)
sys.stderr.write("100 reads; of these:\n  100 (100.00%) were paired\n")
print("@HD\tVN:1.6")
print("r1\t99\tchr1\t1\t60\t8M\t=\t1\t8\tACGTACGT\tIIIIIIII")
"""

MOSDEPTH_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "mosdepth"), "w").write("ran")
flagstat = os.path.join("variants/bowtie2/samtools_stats",
                        os.environ.get("STUB_SAMPLE", "S1") + ".mapped.sorted.bam.flagstat")
if not os.path.exists(flagstat):
    sys.stderr.write("dependency flagstat missing before mosdepth\n")
    sys.exit(3)
mapped = int(open(flagstat).read().split()[0])
if mapped <= 0:
    sys.stderr.write("gate should have skipped zero mapped\n")
    sys.exit(4)
prefix = args[-2]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
open(prefix + ".mosdepth.global.dist.txt", "w").write("0\t100\t1\n")
open(prefix + ".mosdepth.summary.txt", "w").write("chrom\tlength\tbases\tmean\tmin\tmax\n")
open(prefix + ".per-base.bed.gz", "wb").write(gzip.compress(b"chr1\t1\t10\t5\n"))
by = args[args.index("--by") + 1] if "--by" in args else None
# mosdepth --by <window> writes 4-column regions (chrom start end mean);
# --by <bed with names> writes 5-column regions (chrom start end name mean).
region_line = b"chr1\t1\t10\t5\n" if (by and by.isdigit()) else b"chr1\t1\t10\tamp1\t5\n"
open(prefix + ".regions.bed.gz", "wb").write(gzip.compress(region_line))
if "--thresholds" in args:
    open(prefix + ".thresholds.bed.gz", "wb").write(gzip.compress(region_line))
"""

MARKER_STUB = r"""
import os, sys
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, os.path.basename(sys.argv[0])), "w").write(" ".join(sys.argv[1:]))
sys.exit(0)
"""

IVAR_STUB = r"""
import os, sys
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "ivar"), "w").write(" ".join(sys.argv[1:]))
args = sys.argv[1:]
prefix = args[args.index("-p") + 1]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
open(prefix + ".bam", "w").write("BAM\n")
open(prefix + ".ivar.log", "w").write("log\n")
"""

FREYJA_STUB = r"""
import os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "freyja"), "a").write(" ".join(args) + "\n")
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

NANOPORE_MOSDEPTH_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "mosdepth_args.txt"), "a").write(" ".join(args) + "\n")
if os.environ.get("STUB_MOSDEPTH_FAIL") == "1":
    sys.exit(2)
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
for path in files:
    if os.path.basename(path) == omit:
        continue
    if path.endswith(".gz"):
        open(path, "wb").write(gzip.compress(b"chr1\t1\t10\tA\t5\n"))
    else:
        open(path, "w").write("x\n")
if os.environ.get("STUB_MOSDEPTH_EMPTY") == "1":
    for path in files:
        if os.path.exists(path):
            open(path, "w").close()
"""

NANOPORE_PLOT_STUB = r"""
import gzip, math, os, sys
args = sys.argv[1:]
def opt(name):
    return args[args.index(name) + 1] if name in args else None
marker = os.environ.get("STUB_MARKER_DIR")
if marker:
    open(os.path.join(marker, "rscript"), "a").write(" ".join(args) + "\n")
if os.environ.get("STUB_RSCRIPT_FAIL") == "1":
    sys.exit(3)
files = [p for p in (opt("--input_files") or "").split(",") if p]
outdir = opt("--output_dir")
suffix = opt("--output_suffix")
in_suffix = opt("--input_suffix") or ".regions.bed.gz"
os.makedirs(outdir, exist_ok=True)

def read_rows(path):
    if open(path, "rb").read(2) == b"\x1f\x8b":
        with gzip.open(path, "rt") as fh:
            return [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    with open(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh if line.strip()]

first_rows = read_rows(files[0]) if files else []
nf = len(first_rows[0]) if first_rows else 0
# Upstream plot_mosdepth_regions.r: read.delim(...)[, -6] then cbind(sample).
eff = nf - 1 if nf >= 6 else nf
amplicon_shape = (eff + 1 == 6)
header = (["chrom", "start", "end", "region", "coverage", "sample"]
          if amplicon_shape else ["chrom", "start", "end", "coverage", "sample"])
samples = []
per_sample = {}
for path in files:
    base = os.path.basename(path)
    sample = base[:-len(in_suffix)] if base.endswith(in_suffix) else base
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
    open(os.path.join(outdir, f"{sample}.{suffix}.coverage.tsv"), "w").write(
        "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in out_rows))
    if os.environ.get("STUB_RSCRIPT_OMIT_PDF") != sample:
        open(os.path.join(outdir, f"{sample}.{suffix}.coverage.pdf"), "w").write("%PDF-1.4\n")
agg_rows = [row for sample in samples for row in per_sample[sample]]
open(os.path.join(outdir, f"all_samples.{suffix}.coverage.tsv"), "w").write(
    "\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in agg_rows))
if (amplicon_shape and len(files) > 1
        and os.environ.get("STUB_RSCRIPT_OMIT_HEATMAP") != "1"):
    regions = []
    for cols in first_rows:
        if cols[3] not in regions:
            regions.append(cols[3])
    lines = ["sample\t" + "\t".join(regions)]
    for sample in samples:
        vals = {row[3]: float(row[4]) for row in per_sample[sample]}
        lines.append(sample + "\t" + "\t".join(
            "%.6g" % (math.log10(vals.get(r, 0.0) + 1.0)) for r in regions))
    open(os.path.join(outdir, f"all_samples.{suffix}.heatmap.tsv"), "w").write(
        "\n".join(lines) + "\n")
    open(os.path.join(outdir, f"all_samples.{suffix}.heatmap.pdf"), "w").write("%PDF-1.4\n")
"""

PANGOLIN_STUB_RULE = r'''
[[rules]]
name = "pangolin_stub"
input = []
output = ["variants/ivar/consensus/bcftools/pangolin/{sample}.pangolin.csv"]
when = "!config.skip_pangolin"
shell = """
mkdir -p variants/ivar/consensus/bcftools/pangolin
printf 'taxon,lineage\\n{sample},B.1\\n' > "{output[0]}"
"""
'''


def rows_of(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def setup_vcfs(run, samples=("S1", "S2")):
    for s in samples:
        run.write(f"variants/ivar/{s}.sorted.vcf.gz",
                  "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")


def setup_snpsift(run, samples=("S1", "S2")):
    rows = {
        "S1": "chr1\t100\tA\tG\tGENE1\tmissense_variant\tc.1A>G\tp.K1E\n",
        "S2": "chr1\t101\tC\tT\tGENE2\tmissense_variant\tc.1C>T\tp.P1L\n",
    }
    for s in samples:
        run.write(f"variants/ivar/snpeff/{s}.snpsift.txt",
                  "CHROM\tPOS\tREF\tALT\tGENE\tEFFECT\tHGVS_C\tHGVS_P\n" + rows[s])


def setup_pangolin(run, samples=("S1", "S2")):
    for s in samples:
        run.write(f"variants/ivar/consensus/bcftools/pangolin/{s}.pangolin.csv",
                  f"taxon,lineage\n{s},B.1\n")


def scenario_long_table_zero_mixed_skip(tmp):
    tmp = Path(tmp) / "long"
    # zero-variant cohort: stale per-sample files in the real variant dirs
    # must not leak; no Python invocation on the verified-zero path
    run = MinimalRun(Path(tmp) / "zero")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_QUERY_MODE"] = "zero"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    run.set_python("#!/bin/sh\nexit 77\n")
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, samples="first:2")
    assert run.read("variants/ivar/variants_long_table.csv") == "SAMPLE\n", "zero placeholder"
    assert run.exists("variants/ivar/snpeff/S1.snpsift.txt")
    print("PASS engine long-table zero-variant with stale per-sample files")

    # mixed cohort: S2 has zero variants, S2 stale annotations stay on disk
    run = MinimalRun(Path(tmp) / "mixed")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_ZERO_SAMPLES"] = "S2"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, samples="first:2")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert abs(float(rows[0]["AF"]) - 0.4) < 1e-9, rows[0]
    assert rows[0]["LINEAGE"] == "B.1" and rows[0]["GENE"] == "GENE1", rows[0]
    assert run.exists("variants/ivar/snpeff/S2.snpsift.txt")
    print("PASS engine long-table mixed cohort pruning (stale S2)")

    # skip_pangolin=true: stale pangolin CSV files in the real dir must be
    # ignored even when an extra gated pangolin producer is present
    run = MinimalRun(Path(tmp) / "skip")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"],
                        extra_rules=PANGOLIN_STUB_RULE)
    run_ok(run, wf, "--arg", "skip_pangolin=true", samples="first:2")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1", "S2"], rows
    assert "LINEAGE" not in rows[0], rows[0]
    assert run.exists("variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    print("PASS engine long-table skip_pangolin=true ignores stale pangolin")

    # sample subset: stale S2 files in real dirs must be excluded
    run = MinimalRun(Path(tmp) / "subset")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, samples="first:1")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert rows[0]["LINEAGE"] == "B.1" and rows[0]["GENE"] == "GENE1", rows[0]
    assert run.exists("variants/ivar/S2.sorted.vcf.gz")
    print("PASS engine long-table sample subset ignores stale S2 files")

    run = MinimalRun(Path(tmp) / "nopangolin_flag_off")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    setup_vcfs(run)
    setup_snpsift(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"],
                        extra_rules=PANGOLIN_STUB_RULE)
    run_ok(run, wf, "--arg", "skip_pangolin=false", samples="first:2")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["LINEAGE"] for r in rows] == ["B.1", "B.1"], rows
    print("PASS engine long-table skip_pangolin=false")

    # bcftools caller branch (variants_long_table_bcftools)
    run = MinimalRun(Path(tmp) / "bcftools_zero")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_QUERY_MODE"] = "zero"
    run.env["STUB_BCFTOOLS_MODE"] = "1"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    run.set_python("#!/bin/sh\nexit 77\n")
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, "--arg", "variant_caller=bcftools", samples="first:2")
    assert run.read("variants/ivar/variants_long_table.csv") == "SAMPLE\n"
    print("PASS engine bcftools long-table zero-variant with stale files")

    run = MinimalRun(Path(tmp) / "bcftools_mixed")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_ZERO_SAMPLES"] = "S2"
    run.env["STUB_BCFTOOLS_MODE"] = "1"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, "--arg", "variant_caller=bcftools", samples="first:2")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert abs(float(rows[0]["AF"]) - 0.4) < 1e-9 and rows[0]["CALLER"] == "bcftools", rows[0]
    print("PASS engine bcftools long-table mixed cohort with stale S2")

    run = MinimalRun(Path(tmp) / "bcftools_skip_pangolin")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_BCFTOOLS_MODE"] = "1"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"],
                      extra_rules=PANGOLIN_STUB_RULE)
    run_ok(run, wf, "--arg", "variant_caller=bcftools", "--arg", "skip_pangolin=true",
           samples="first:2")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1", "S2"], rows
    assert "LINEAGE" not in rows[0] and rows[0]["CALLER"] == "bcftools", rows[0]
    print("PASS engine bcftools long-table skip_pangolin=true stale pangolin")

    run = MinimalRun(Path(tmp) / "bcftools_subset")
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.env["STUB_BCFTOOLS_MODE"] = "1"
    setup_vcfs(run)
    setup_snpsift(run)
    setup_pangolin(run)
    wf = run.workflow(["variants_long_table", "variants_long_table_bcftools"])
    run_ok(run, wf, "--arg", "variant_caller=bcftools", samples="first:1")
    rows = rows_of(run.path("variants/ivar/variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert rows[0]["CALLER"] == "bcftools" and rows[0]["LINEAGE"] == "B.1", rows[0]
    assert run.exists("variants/ivar/S2.sorted.vcf.gz")
    print("PASS engine bcftools long-table sample subset ignores stale S2")


def scenario_long_table_all_candidates_absent(tmp):
    tmp = Path(tmp) / "long_absent"
    # No VCF/SnpSift/Pangolin candidate files exist anywhere on disk. The
    # anchored builder script keeps optional="any" satisfied on both engines,
    # so each rule executes and must take the shell's verified zero-input
    # placeholder path: header-only SAMPLE, zero data rows, no tool calls.
    cases = [
        ("variants_long_table", [],
         "variants/ivar/variants_long_table.csv"),
        ("variants_long_table_bcftools", ["--arg", "variant_caller=bcftools"],
         "variants/ivar/variants_long_table.csv"),
        ("additional_annotation",
         ["--arg", "additional_annotation=reference/genome.gff"],
         "variants/ivar/additional_variants_long_table.csv"),
    ]
    for name, extra_args, out_rel in cases:
        run = MinimalRun(tmp / name)
        # Any tool/Python invocation would fail loudly: the zero-input path
        # writes the placeholder without running the builder or query tools.
        run.set_python("#!/bin/sh\nexit 77\n")
        for tool in ("bcftools", "snpEff", "SnpSift", "bgzip", "tabix"):
            run.write_stub(tool, "exit 88\n")
        if name == "additional_annotation":
            # Real-run reference inputs are present; only variant candidates
            # are absent.
            run.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
            run.write("reference/genome.gff",
                      "##gff-version 3\nchr1\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n")
            run.write("reference/snpeff_db_additional/genome/snpEffectPredictor.bin",
                      "DB")
            run.write("reference/snpeff.config.additional", "genome.genome : genome\n")
        wf = run.workflow([name])
        run_ok(run, wf, *extra_args, samples="first:2")
        out = run.path(out_rel)
        assert out.exists(), f"{name}: no output when all candidates are absent"
        assert out.read_text() == "SAMPLE\n", (name, out.read_text())
        assert rows_of(out) == [], (name, rows_of(out))
        checkpoint = json.loads(run.read(".oxo-flow/checkpoint.json"))
        assert name in checkpoint.get("completed_rules", []), checkpoint
        assert not checkpoint.get("skipped_attempts"), checkpoint
        print(f"PASS engine {name}: all candidates absent -> header-only placeholder")


def setup_additional(run):
    run.write_stub("bcftools", QUERY_STUB, python=True)
    run.write_stub("snpEff", SNPEFF_STUB, python=True)
    run.write_stub("SnpSift", SNPSIFT_STUB, python=True)
    run.write_stub("bgzip", BGZIP_STUB, python=True)
    run.write_stub("tabix", TABIX_STUB, python=True)
    run.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
    run.write("reference/genome.gff", "##gff-version 3\nchr1\tx\tgene\t1\t3\t.\t+\t.\tID=g1\n")
    run.write("reference/snpeff_db_additional/genome/snpEffectPredictor.bin", "DB")
    run.write("reference/snpeff.config.additional", "genome.genome : genome\n")
    setup_vcfs(run)


def scenario_additional_annotation(tmp):
    tmp = Path(tmp) / "add"
    # mixed cohort: S2 zero query rows; stale S2 pangolin remains on disk
    run = MinimalRun(Path(tmp) / "mixed")
    setup_additional(run)
    run.env["STUB_ZERO_SAMPLES"] = "S2"
    setup_pangolin(run)
    wf = run.workflow(["additional_annotation"])
    run_ok(run, wf, "--arg", "additional_annotation=reference/genome.gff",
           "--arg", "skip_pangolin=false", samples="first:2")
    rows = rows_of(run.path("variants/ivar/additional_variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert abs(float(rows[0]["AF"]) - 0.4) < 1e-9, rows[0]
    assert rows[0]["LINEAGE"] == "B.1" and rows[0]["GENE"] == "GENE1", rows[0]
    assert run.exists("variants/ivar/consensus/bcftools/pangolin/S2.pangolin.csv")
    print("PASS engine additional_annotation mixed cohort with stale S2")

    # zero-variant cohort: stale per-sample files in real dirs, placeholder
    run = MinimalRun(Path(tmp) / "zero")
    setup_additional(run)
    setup_pangolin(run)
    run.env["STUB_QUERY_MODE"] = "zero"
    run.set_python("#!/bin/sh\nexit 77\n")
    wf = run.workflow(["additional_annotation"])
    run_ok(run, wf, "--arg", "additional_annotation=reference/genome.gff", samples="first:2")
    assert run.read("variants/ivar/additional_variants_long_table.csv") == "SAMPLE\n"
    assert run.exists("variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    print("PASS engine additional_annotation zero-variant with stale files")

    # skip_pangolin=true: stale pangolin files must be excluded
    run = MinimalRun(Path(tmp) / "skip")
    setup_additional(run)
    setup_pangolin(run)
    wf = run.workflow(["additional_annotation"])
    run_ok(run, wf, "--arg", "additional_annotation=reference/genome.gff",
           "--arg", "skip_pangolin=true", samples="first:2")
    rows = rows_of(run.path("variants/ivar/additional_variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1", "S2"], rows
    assert "LINEAGE" not in rows[0], rows[0]
    assert run.exists("variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    print("PASS engine additional_annotation skip_pangolin=true stale pangolin")

    # sample subset: stale S2 VCF/pangolin files must be excluded
    run = MinimalRun(Path(tmp) / "subset")
    setup_additional(run)
    setup_pangolin(run)
    wf = run.workflow(["additional_annotation"])
    run_ok(run, wf, "--arg", "additional_annotation=reference/genome.gff", samples="first:1")
    rows = rows_of(run.path("variants/ivar/additional_variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1"], rows
    assert rows[0]["LINEAGE"] == "B.1" and rows[0]["GENE"] == "GENE1", rows[0]
    assert run.exists("variants/ivar/S2.sorted.vcf.gz")
    print("PASS engine additional_annotation sample subset ignores stale S2")

    # nanopore branch: AD query format + artic_minion caller
    run = MinimalRun(Path(tmp) / "nanopore")
    setup_additional(run)
    run.env["STUB_BCFTOOLS_MODE"] = "1"
    setup_pangolin(run)
    wf = run.workflow(["additional_annotation"])
    run_ok(run, wf, "--arg", "additional_annotation=reference/genome.gff",
           "--arg", "platform=nanopore", samples="first:2")
    rows = rows_of(run.path("variants/ivar/additional_variants_long_table.csv"))
    assert [r["SAMPLE"] for r in rows] == ["S1", "S2"], rows
    assert rows[0]["CALLER"] == "artic_minion" and abs(float(rows[0]["AF"]) - 0.4) < 1e-9, rows[0]
    print("PASS engine additional_annotation nanopore artic_minion branch")


def scenario_parallel_flagstat_dependency(tmp):
    run = MinimalRun(Path(tmp) / "parallel")
    run.write_stub("samtools", SAMTOOLS_STUB, python=True)
    run.write_stub("mosdepth", MOSDEPTH_STUB, python=True)
    run.env["STUB_VIEW_SLEEP"] = "2"
    run.env["STUB_FLAGSTAT_MAPPED"] = "100"
    run.env["STUB_SAMPLE"] = "S1"
    run.env["STUB_MARKER_DIR"] = str(run.root / "markers")
    (run.root / "markers").mkdir()
    fastq_gz(run.path("fastq/S1.fastq.gz"), 20)
    for rel in ("variants/artic_minion/S1.sorted.bam",
                "variants/artic_minion/S1.sorted.bam.bai",
                "variants/artic_minion/S1.primertrimmed.rg.sorted.bam",
                "variants/artic_minion/S1.primertrimmed.rg.sorted.bam.bai"):
        run.write(rel, "dummy")
    wf = run.workflow(["filter_bam_samtools_nanopore", "mosdepth_genome_nanopore"],
                        strip_depends=False)
    run_ok(run, wf, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5",
           "--arg", "min_mapped_reads=1", samples="first:1", jobs="4")
    flagstat = run.read("variants/bowtie2/samtools_stats/S1.mapped.sorted.bam.flagstat")
    assert flagstat.startswith("100 + 0 mapped"), flagstat
    assert run.exists("variants/mosdepth/S1.reference.mosdepth.summary.txt")
    assert run.exists("markers/mosdepth")
    print("PASS engine parallel flagstat dependency (-j 4, 2s producer)")


def scenario_min_guppyplex_propagation(tmp):
    run = MinimalRun(Path(tmp) / "skip_low_reads")
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    for tool in ("artic", "samtools", "bcftools", "vcfuniq", "bgzip", "tabix",
                 "snpEff", "SnpSift"):
        run.write_stub(tool, MARKER_STUB, python=True)
    fastq_gz(run.path("fastq/S1.fastq.gz"), 1)
    for rel in ("fastq/S1.variants.fastq.gz",
                "reference/genome.fa", "reference/primers.bed",
                "variants/artic_minion/S1.pass.vcf.gz",
                "variants/artic_minion/S1.pass.vcf.gz.tbi",
                "variants/artic_minion/S1.sorted.bam",
                "variants/artic_minion/S1.sorted.bam.bai",
                "variants/ivar/S1.sorted.vcf.gz",
                "reference/snpeff_db/genome/snpEffectPredictor.bin",
                "reference/snpeff.config",
                "variants/ivar/snpeff/S1.snpeff.vcf.gz"):
        run.write(rel, "dummy")
    names = ["artic_minion", "vcfuniq_nanopore", "filter_bam_samtools_nanopore",
             "bcftools_stats_nanopore", "snpeff_ann", "snpsift_extract"]
    wf = run.workflow(names, strip_depends=True)
    run_ok(run, wf, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=10",
           samples="first:1")
    assert list(markers.iterdir()) == [], [p.name for p in markers.iterdir()]
    for rel in ("variants/artic_minion/S1.primertrimmed.rg.sorted.bam",
                "variants/artic_minion/S1.consensus.fa",
                "variants/bowtie2/S1.mapped.sorted.bam",
                "variants/bcftools_stats/S1.bcftools.stats.txt",
                "variants/ivar/snpeff/S1.snpeff.csv",
                "variants/ivar/snpeff/S1.snpsift.txt"):
        # these paths were not pre-seeded; a gated rule must not produce them
        assert not run.exists(rel), rel
    # pre-seeded dummy inputs must be untouched (no producer overwrote them)
    for rel in ("variants/artic_minion/S1.pass.vcf.gz",
                "variants/artic_minion/S1.sorted.bam",
                "variants/ivar/S1.sorted.vcf.gz",
                "variants/ivar/snpeff/S1.snpeff.vcf.gz"):
        assert run.read(rel) == "dummy", rel
    print("PASS engine min_guppyplex_reads gate skips all downstream nanopore rules")


def scenario_reads_count_control(tmp):
    head = r"""
[workflow]
name = "reads_gate"
version = "1.0.0"
[config]
min_guppyplex_reads = 10
[[sample_groups]]
name = "cohort"
samples = ["S1"]
"""
    extra = r'''
[[rules]]
name = "reads_gate"
input = []
output = ["marker.txt"]
when = "reads_count('fastq/{sample}.fastq.gz') > config.min_guppyplex_reads"
shell = """
printf 'ran\n' > "{output[0]}"
"""
'''
    run = MinimalRun(Path(tmp) / "high")
    fastq_gz(run.path("fastq/S1.fastq.gz"), 20)
    wf = run.workflow([], head=head, extra_rules=extra)
    run_ok(run, wf, samples="first:1")
    assert run.read("marker.txt") == "ran\n"
    run = MinimalRun(Path(tmp) / "low")
    fastq_gz(run.path("fastq/S1.fastq.gz"), 1)
    wf = run.workflow([], head=head, extra_rules=extra)
    run_ok(run, wf, samples="first:1")
    assert not run.exists("marker.txt")
    print("PASS engine reads_count strict > gate control")


def scenario_align_zero_mapped(tmp):
    run = MinimalRun(Path(tmp) / "zero_mapped")
    run.write_stub("samtools", SAMTOOLS_STUB, python=True)
    run.write_stub("bowtie2", BOWTIE2_STUB, python=True)
    run.write_stub("ivar", IVAR_STUB, python=True)
    run.env["STUB_MAPPED"] = "0"
    run.env["STUB_FLAGSTAT_MAPPED"] = "0"
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 5)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 5)
    for suffix in ("1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"):
        run.write(f"reference/bowtie2/genome.fa.{suffix}", "idx")
    run.write("reference/primers.bed", "chr1\t1\t10\tp1\t1\t+\n")
    wf = run.workflow(["align_bowtie2", "bam_sort_index", "ivar_trim"],
                        strip_depends=True)
    run_ok(run, wf, "--arg", "min_mapped_reads=1", samples="first:1")
    assert run.exists("variants/bowtie2/S1.bam")
    assert run.exists("variants/bowtie2/S1.sorted.bam")
    flagstat = run.read("variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat")
    assert flagstat.startswith("0 + 0 mapped"), flagstat
    assert not run.exists("markers/ivar"), "ivar_trim must be gated out at 0 mapped"
    assert not run.exists("variants/bowtie2/S1.ivar_trim.bam")
    print("PASS engine align_bowtie2 accepts valid 0-mapped BAM and gates downstream")

    # a real tool failure still fails the rule
    fresh = MinimalRun(Path(tmp) / "tool_fail")
    fresh.write_stub("samtools", SAMTOOLS_STUB, python=True)
    fresh.write_stub("bowtie2", BOWTIE2_STUB, python=True)
    fresh.env["STUB_BOWTIE2_FAIL"] = "1"
    fastq_gz(fresh.path("fastp/S1_1.fastp.fastq.gz"), 5)
    fastq_gz(fresh.path("fastp/S1_2.fastp.fastq.gz"), 5)
    for suffix in ("1.bt2", "2.bt2", "3.bt2", "4.bt2", "rev.1.bt2", "rev.2.bt2"):
        fresh.write(f"reference/bowtie2/genome.fa.{suffix}", "idx")
    wf = fresh.workflow(["align_bowtie2"], strip_depends=True)
    run_fail(fresh, wf, samples="first:1")
    assert not fresh.exists("variants/bowtie2/S1.bam")
    print("PASS engine align_bowtie2 real tool failure still fails")


def setup_freyja_case(run, platform, mapped=100, reads=20):
    run.write_stub("freyja", FREYJA_STUB, python=True)
    # Real iVar/Freyja variants.tsv schema: PVAL is column 13, PASS column 14.
    header = (
        "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\t"
        "ALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\tGFF_FEATURE\tREF_CODON\t"
        "REF_AA\tALT_CODON\tALT_AA\tPOS_AA"
    )
    passing = "\t".join(["x"] * 12 + ["0.01", "TRUE", "CDS", "AAA", "K", "ATA", "I", "5"])
    failing = "\t".join(["x"] * 12 + ["0.99", "FALSE", "CDS", "AAA", "K", "ATA", "I", "5"])
    run.write("variants/freyja/variants/S1.variants.tsv",
              header + "\n" + passing + "\n" + failing + "\n")
    run.write("variants/freyja/variants/S1.depth.tsv", "depth\n1\n")
    run.write("reference/freyja_barcodes.csv", "lineage\nB.0\n")
    run.write("reference/freyja_lineages.json", "{}\n")
    run.write("reference/freyja_db/usher_barcodes.feather", "x")
    run.write("reference/freyja_db/curated_lineages.json", "{}\n")
    if platform == "nanopore":
        fastq_gz(run.path("fastq/S1.fastq.gz"), reads)
        flagstat = "variants/bowtie2/samtools_stats/S1.mapped.sorted.bam.flagstat"
    else:
        flagstat = "variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat"
    run.write(flagstat, f"{mapped} + 0 mapped (0.00% : N/A)\n")
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    return markers


def scenario_freyja_gates(tmp):
    tmp = Path(tmp) / "freyja"
    cases = [
        ("illumina_run", "illumina", False, 100, 20, [], "both"),
        ("illumina_low_mapped", "illumina", False, 0, 20, [], "none"),
        ("nanopore_run", "nanopore", False, 100, 20, [], "both"),
        ("nanopore_low_reads", "nanopore", False, 100, 1, [], "none"),
        ("illumina_updated_run", "illumina", True, 100, 20, [], "both"),
        ("illumina_updated_low_mapped", "illumina", True, 0, 20, [], "none"),
        ("nanopore_updated_run", "nanopore", True, 100, 20, [], "both"),
        ("nanopore_updated_low_reads", "nanopore", True, 100, 1, [], "none"),
        ("illumina_updated_skip_boot", "illumina", True, 100, 20,
         ["--arg", "skip_freyja_boot=true"], "demix_only"),
        ("illumina_skip_freyja", "illumina", False, 100, 20,
         ["--arg", "skip_freyja=true"], "none"),
        ("illumina_skip_boot", "illumina", False, 100, 20,
         ["--arg", "skip_freyja_boot=true"], "demix_only"),
    ]
    for name, platform, updated, mapped, reads, extra, expected in cases:
        run = MinimalRun(tmp / name)
        markers = setup_freyja_case(run, platform, mapped=mapped, reads=reads)
        names = (["freyja_demix_updated", "freyja_boot_updated"] if updated
                 else ["freyja_demix", "freyja_boot"])
        wf = run.workflow(names, strip_depends=True)
        args = ["--arg", "min_mapped_reads=1"]
        if platform == "nanopore":
            args += ["--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5"]
        if updated:
            args += ["--arg", "freyja_barcodes=", "--arg", "freyja_lineages=",
                     "--arg", "freyja_db_name=reference/freyja_db"]
        else:
            args += ["--arg", "freyja_barcodes=reference/freyja_barcodes.csv",
                     "--arg", "freyja_lineages=reference/freyja_lineages.json"]
        run_ok(run, wf, *args, *extra, samples="first:1")
        demix = run.exists("variants/freyja/demix/S1.tsv")
        boot = (run.exists("variants/freyja/bootstrap/S1.lineages.csv") and
                run.exists("variants/freyja/bootstrap/S1_summarized.csv"))
        marker = run.exists("markers/freyja")
        marker_text = run.read("markers/freyja") if marker else ""
        if expected == "both":
            assert demix and boot and marker, (name, demix, boot, marker)
            assert "demix" in marker_text and "boot" in marker_text, marker_text
            assert run.read("variants/freyja/bootstrap/S1.lineages.csv").startswith("lineage,abundance")
        elif expected == "demix_only":
            assert demix and not boot and marker, (name, demix, boot, marker)
            assert "demix" in marker_text and "boot" not in marker_text, marker_text
        else:
            assert not demix and not boot and not marker, (name, demix, boot, marker)
        print(f"PASS engine Freyja {name}: {expected}")
    print("PASS engine Freyja when gates (both platforms, updated and skip flags)")


def scenario_nanopore_mosdepth_outputs(tmp):
    def make_run(name):
        run = MinimalRun(Path(tmp) / name)
        markers = run.root / "markers"
        markers.mkdir()
        run.env["STUB_MARKER_DIR"] = str(markers)
        run.write_stub("mosdepth", NANOPORE_MOSDEPTH_STUB, python=True)
        run.write("variants/artic_minion/S1.primertrimmed.rg.sorted.bam", "BAM\n")
        run.write("variants/artic_minion/S1.primertrimmed.rg.sorted.bam.bai", "BAI\n")
        run.write("reference/primers.collapsed.bed", "chr1\t1\t10\tamp1\n")
        fastq_gz(run.path("fastq/S1.fastq.gz"), 20)
        run.write("variants/bowtie2/samtools_stats/S1.mapped.sorted.bam.flagstat",
                  "100 + 0 mapped (100.00% : N/A)\n")
        return run, markers

    run, markers = make_run("np_mosdepth_amplicon")
    wf = run.workflow(["mosdepth_amplicon_nanopore"])
    run_ok(run, wf, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5",
           "--arg", "min_mapped_reads=1", samples="first:1")
    for rel in (
        "variants/mosdepth/S1.amplicon.mosdepth.global.dist.txt",
        "variants/mosdepth/S1.amplicon.mosdepth.summary.txt",
        "variants/mosdepth/S1.amplicon.per-base.bed.gz",
        "variants/mosdepth/S1.amplicon.regions.bed.gz",
        "variants/mosdepth/S1.amplicon.thresholds.bed.gz",
    ):
        assert run.exists(rel) and run.path(rel).stat().st_size > 0, rel
    margs = (markers / "mosdepth_args.txt").read_text()
    for flag in ("--fast-mode", "--use-median", "--thresholds 0,1,10,50,100,500",
                 "--by reference/primers.collapsed.bed"):
        assert flag in margs, (flag, margs)
    print("PASS engine nanopore amplicon mosdepth outputs validated")

    run2, _ = make_run("np_mosdepth_missing_output")
    run2.env["STUB_MOSDEPTH_OMIT"] = "S1.amplicon.thresholds.bed.gz"
    wf2 = run2.workflow(["mosdepth_amplicon_nanopore"])
    run_fail(run2, wf2, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5",
             "--arg", "min_mapped_reads=1", samples="first:1")
    print("PASS engine nanopore amplicon mosdepth rejects missing declared output")

    run3, markers3 = make_run("np_mosdepth_genome")
    wf3 = run3.workflow(["mosdepth_genome_nanopore"])
    run_ok(run3, wf3, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5",
           "--arg", "min_mapped_reads=1", samples="first:1")
    for rel in (
        "variants/mosdepth/S1.reference.mosdepth.global.dist.txt",
        "variants/mosdepth/S1.reference.mosdepth.summary.txt",
        "variants/mosdepth/S1.reference.per-base.bed.gz",
        "variants/mosdepth/S1.reference.regions.bed.gz",
    ):
        assert run3.exists(rel) and run3.path(rel).stat().st_size > 0, rel
    gargs = (markers3 / "mosdepth_args.txt").read_text()
    assert "--fast-mode --by 200" in gargs, gargs
    print("PASS engine nanopore genome mosdepth outputs validated")


def scenario_nanopore_plot_outputs(tmp):
    def make_run(name, suffix, rows, samples=("S1", "S2"), mapped=None, reads=20):
        run = MinimalRun(Path(tmp) / name)
        markers = run.root / "markers"
        markers.mkdir()
        run.env["STUB_MARKER_DIR"] = str(markers)
        run.write_stub("Rscript", NANOPORE_PLOT_STUB, python=True)
        for s in samples:
            write_gz(run.path(f"variants/mosdepth/{s}.{suffix}.regions.bed.gz"), rows)
            m = 5000 if mapped is None else mapped.get(s, 5000)
            run.write(f"variants/bowtie2/samtools_stats/{s}.mapped.sorted.bam.flagstat",
                      f"{m} + 0 mapped (100.00% : N/A)\n")
            fastq_gz(run.path(f"fastq/{s}.fastq.gz"), reads)
        return run, markers

    args = ("--arg", "platform=nanopore", "--arg", "skip_variants=false",
            "--arg", "skip_mosdepth=false")

    # Real mosdepth --by 200 genome regions are 4-column; upstream R emits
    # per-sample coverage only, no heatmap, for any cohort size.
    run, markers = make_run("np_plot_genome", "reference", GENOME_BED_TEXT)
    wf = run.workflow(["plot_mosdepth_genome_nanopore"])
    run_ok(run, wf, *args, samples="first:2")
    assert (markers / "rscript").exists(), "Rscript was not invoked"
    rargs = (markers / "rscript").read_text()
    assert len(rargs.strip().splitlines()) == 1, rargs
    assert "S1.reference.regions.bed.gz" in rargs
    assert "S2.reference.regions.bed.gz" in rargs
    for rel in (
        "variants/mosdepth/genome/all_samples.reference.coverage.tsv",
        "variants/mosdepth/genome/all_samples.reference.heatmap.tsv",
        "variants/mosdepth/genome/all_samples.reference.heatmap.pdf",
        "variants/mosdepth/genome/S1.reference.coverage.tsv",
        "variants/mosdepth/genome/S1.reference.coverage.pdf",
        "variants/mosdepth/genome/S2.reference.coverage.tsv",
        "variants/mosdepth/genome/S2.reference.coverage.pdf",
    ):
        assert run.exists(rel) and run.path(rel).stat().st_size > 0, rel
    cov = run.read("variants/mosdepth/genome/all_samples.reference.coverage.tsv")
    assert cov.startswith("chrom\tstart\tend\tcoverage\tsample\n"), cov
    assert "\tS1\n" in cov and "\tS2\n" in cov, cov
    assert run.read(
        "variants/mosdepth/genome/all_samples.reference.heatmap.tsv") == "sample\tnote\n"
    print("PASS engine nanopore genome plot 4-column no-heatmap contract")

    # Upstream nanopore plots gate on !skip_mosdepth only (skip_variants does
    # not skip them; the nanopore mosdepth producers are not skip_variants-gated).
    run_sv, markers_sv = make_run("np_plot_skip_variants", "reference", GENOME_BED_TEXT)
    wf_sv = run_sv.workflow(["plot_mosdepth_genome_nanopore"])
    run_ok(run_sv, wf_sv, "--arg", "platform=nanopore", "--arg", "skip_variants=true",
           "--arg", "skip_mosdepth=false", samples="first:2")
    assert run_sv.exists("variants/mosdepth/genome/all_samples.reference.coverage.tsv")
    assert (markers_sv / "rscript").exists()
    run_skip, markers_skip = make_run("np_plot_skip_mosdepth", "reference", GENOME_BED_TEXT)
    wf_skip = run_skip.workflow(["plot_mosdepth_genome_nanopore"])
    run_ok(run_skip, wf_skip, "--arg", "platform=nanopore",
           "--arg", "skip_mosdepth=true", samples="first:2")
    assert not run_skip.exists("variants/mosdepth/genome")
    assert not (markers_skip / "rscript").exists()
    print("PASS engine nanopore plot gating matches upstream (!skip_mosdepth only)")

    run2, markers2 = make_run("np_plot_amplicon", "amplicon", AMPLICON_BED_TEXT)
    wf2 = run2.workflow(["plot_mosdepth_amplicon_nanopore"])
    run_ok(run2, wf2, *args, samples="first:2")
    assert (markers2 / "rscript").exists(), "Rscript was not invoked"
    assert len((markers2 / "rscript").read_text().strip().splitlines()) == 1
    for rel in (
        "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
        "variants/mosdepth/amplicon/all_samples.amplicon.coverage.tsv",
        "variants/mosdepth/amplicon/all_samples.amplicon.heatmap.tsv",
        "variants/mosdepth/amplicon/all_samples.amplicon.heatmap.pdf",
        "variants/mosdepth/amplicon/S1.amplicon.coverage.tsv",
        "variants/mosdepth/amplicon/S1.amplicon.coverage.pdf",
        "variants/mosdepth/amplicon/S2.amplicon.coverage.tsv",
        "variants/mosdepth/amplicon/S2.amplicon.coverage.pdf",
    ):
        assert run2.exists(rel) and run2.path(rel).stat().st_size > 0, rel
    assert "sample\tamp1\tamp2" in run2.read(
        "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv")
    print("PASS engine nanopore amplicon 5-column plot outputs validated")

    # Selected-sample filter: S1 only even when the S2 production bed exists.
    run_sub, markers_sub = make_run("np_plot_subset", "amplicon", AMPLICON_BED_TEXT)
    wf_sub = run_sub.workflow(["plot_mosdepth_amplicon_nanopore"])
    run_ok(run_sub, wf_sub, *args, samples="first:1")
    rargs_sub = (markers_sub / "rscript").read_text()
    assert "S1.amplicon.regions.bed.gz" in rargs_sub
    assert "S2.amplicon.regions.bed.gz" not in rargs_sub
    mqc_sub = run_sub.read("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv")
    assert {line.split("\t")[0] for line in mqc_sub.splitlines()[1:]} == {"S1"}
    print("PASS engine nanopore plot selected-sample filter")

    # min_mapped_reads gate: stale S2 bed below threshold is dropped, S1 plots.
    run_gate, markers_gate = make_run(
        "np_plot_gate", "amplicon", AMPLICON_BED_TEXT, mapped={"S1": 5000, "S2": 0})
    run_ok(run_gate, run_gate.workflow(["plot_mosdepth_amplicon_nanopore"]),
           *args, samples="first:2")
    rargs_gate = (markers_gate / "rscript").read_text()
    assert "S1.amplicon.regions.bed.gz" in rargs_gate
    assert "S2.amplicon.regions.bed.gz" not in rargs_gate
    mqc_gate = run_gate.read("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv")
    assert {line.split("\t")[0] for line in mqc_gate.splitlines()[1:]} == {"S1"}
    print("PASS engine nanopore plot min_mapped_reads gate filter")

    # All gate-failed with stale production beds: sentinel, never Rscript.
    run_stale, markers_stale = make_run(
        "np_plot_stale_all_failed", "amplicon", AMPLICON_BED_TEXT,
        mapped={"S1": 0, "S2": 0})
    run_ok(run_stale, run_stale.workflow(["plot_mosdepth_amplicon_nanopore"]),
           *args, samples="first:2")
    assert not (markers_stale / "rscript").exists(), "stale beds reached Rscript"
    assert run_stale.exists("variants/mosdepth/amplicon/NO_INPUTS.txt")
    assert run_stale.read(
        "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv") == "sample\n"
    assert run_stale.exists("variants/mosdepth/S1.amplicon.regions.bed.gz")
    assert run_stale.exists("variants/mosdepth/S2.amplicon.regions.bed.gz")
    print("PASS engine nanopore stale gate-failed beds sentinel")

    # Low guppyplex reads below min: all dropped, no Rscript, sentinel.
    run_low, markers_low = make_run(
        "np_plot_low_reads", "amplicon", AMPLICON_BED_TEXT, reads=5)
    run_ok(run_low, run_low.workflow(["plot_mosdepth_amplicon_nanopore"]),
           *args, samples="first:2")
    assert not (markers_low / "rscript").exists()
    assert run_low.exists("variants/mosdepth/amplicon/NO_INPUTS.txt")
    assert run_low.read(
        "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv") == "sample\n"
    print("PASS engine nanopore guppyplex reads gate filter")

    run3, markers3 = make_run("np_plot_fail", "amplicon", AMPLICON_BED_TEXT)
    run3.env["STUB_RSCRIPT_FAIL"] = "1"
    wf3 = run3.workflow(["plot_mosdepth_amplicon_nanopore"])
    run_fail(run3, wf3, *args, samples="first:2")
    assert (markers3 / "rscript").exists()
    assert not run3.exists("variants/mosdepth/amplicon")
    assert not run3.exists("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv")
    print("PASS engine nanopore plot rejects Rscript failure")


def scenario_illumina_plot_outputs(tmp):
    def make_run(name, subdir, rows, samples=("S1", "S2"), mapped=None):
        run = MinimalRun(Path(tmp) / name)
        markers = run.root / "markers"
        markers.mkdir()
        run.env["STUB_MARKER_DIR"] = str(markers)
        run.write_stub("Rscript", NANOPORE_PLOT_STUB, python=True)
        for s in samples:
            write_gz(run.path(
                f"variants/bowtie2/mosdepth/{subdir}/{s}.mosdepth.regions.bed.gz"), rows)
            m = 5000 if mapped is None else mapped.get(s, 5000)
            run.write(f"variants/bowtie2/samtools_stats/{s}.sorted.bam.flagstat",
                      f"{m} + 0 mapped (100.00% : N/A)\n")
        return run, markers

    # Production 4-column genome beds: Rscript runs, real rows published,
    # only the declared heatmap sentinel is emitted for the no-heatmap shape.
    run, markers = make_run("ill_genome_plot", "genome", GENOME_BED_TEXT)
    run_ok(run, run.workflow(["plot_mosdepth_genome"]), samples="first:2")
    assert (markers / "rscript").exists(), "Rscript was not invoked"
    rargs = (markers / "rscript").read_text()
    assert len(rargs.strip().splitlines()) == 1, rargs
    assert "S1.mosdepth.regions.bed.gz" in rargs
    assert "S2.mosdepth.regions.bed.gz" in rargs
    assert "--input_suffix .mosdepth.regions.bed.gz" in rargs
    cov = run.read("variants/bowtie2/mosdepth/genome/all_samples.mosdepth.coverage.tsv")
    assert cov.startswith("chrom\tstart\tend\tcoverage\tsample\n"), cov
    assert "chr1\t1\t200\t5\tS1" in cov
    assert "chr1\t201\t400\t7\tS2" in cov
    assert "S1.mosdepth" not in cov
    assert run.read(
        "variants/bowtie2/mosdepth/genome/all_samples.mosdepth.heatmap.tsv") == "sample\tnote\n"
    assert not run.exists("variants/bowtie2/mosdepth/genome/NO_INPUTS.txt")
    print("PASS engine Illumina genome plot production names + Rscript ran")

    # Production 5-column amplicon beds: real heatmap data published.
    run2, markers2 = make_run("ill_amplicon_plot", "amplicon", AMPLICON_BED_TEXT)
    run_ok(run2, run2.workflow(["plot_mosdepth_amplicon"]), samples="first:2")
    rargs2 = (markers2 / "rscript").read_text()
    assert len(rargs2.strip().splitlines()) == 1, rargs2
    assert "S1.mosdepth.regions.bed.gz" in rargs2
    assert "--input_suffix .mosdepth.regions.bed.gz" in rargs2
    cov2 = run2.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.coverage.tsv")
    assert "chr1\t1\t10\tamp1\t5\tS1" in cov2
    ht = run2.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.heatmap.tsv")
    assert "sample\tamp1\tamp2" in ht and "S1\t" in ht and "S1.mosdepth" not in ht
    print("PASS engine Illumina amplicon plot production names + real heatmap")

    # Sample subset: S2 production bed on disk must not leak.
    run3, markers3 = make_run("ill_amplicon_subset", "amplicon", AMPLICON_BED_TEXT)
    run_ok(run3, run3.workflow(["plot_mosdepth_amplicon"]), samples="first:1")
    rargs3 = (markers3 / "rscript").read_text()
    assert "S1.mosdepth.regions.bed.gz" in rargs3
    assert "S2.mosdepth.regions.bed.gz" not in rargs3
    cov3 = run3.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.coverage.tsv")
    assert "\tS1\n" in cov3 and "\tS2\n" not in cov3
    print("PASS engine Illumina plot selected-sample filter")

    # min_mapped_reads gate: S2 below threshold dropped, S1 published.
    run4, markers4 = make_run("ill_genome_gate", "genome", GENOME_BED_TEXT,
                              mapped={"S1": 5000, "S2": 0})
    run_ok(run4, run4.workflow(["plot_mosdepth_genome"]), samples="first:2")
    rargs4 = (markers4 / "rscript").read_text()
    assert "S1.mosdepth.regions.bed.gz" in rargs4
    assert "S2.mosdepth.regions.bed.gz" not in rargs4
    cov4 = run4.read("variants/bowtie2/mosdepth/genome/all_samples.mosdepth.coverage.tsv")
    assert "\tS1\n" in cov4 and "\tS2\n" not in cov4
    print("PASS engine Illumina plot min_mapped_reads gate filter")

    # All gate-failed with stale production beds: sentinel and no Rscript.
    run5, markers5 = make_run("ill_amplicon_all_gate", "amplicon", AMPLICON_BED_TEXT,
                              mapped={"S1": 0, "S2": 0})
    run_ok(run5, run5.workflow(["plot_mosdepth_amplicon"]), samples="first:2")
    assert not (markers5 / "rscript").exists(), "stale beds reached Rscript"
    assert run5.exists("variants/bowtie2/mosdepth/amplicon/NO_INPUTS.txt")
    assert run5.read(
        "variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.heatmap.tsv") == "sample\tnote\n"
    assert run5.read(
        "variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.coverage.tsv"
    ) == "chrom\tstart\tend\tregion\tcoverage\tsample\n"
    assert run5.exists("variants/bowtie2/mosdepth/amplicon/S1.mosdepth.regions.bed.gz")
    print("PASS engine Illumina stale gate-failed beds sentinel")


def scenario_plot_all_filtered(tmp):
    """All samples fail min_mapped_reads: mosdepth rules are skipped by their
    runtime gates, but the statically-gated plot rules still run and must emit
    the upstream empty-channel sentinels instead of failing. Stale production
    beds from an earlier run are present and must be ignored."""
    for name, mosdepth_rule, plot_rule, subdir in (
        ("ill_genome_all_filtered", "mosdepth_genome", "plot_mosdepth_genome", "genome"),
        ("ill_amplicon_all_filtered", "mosdepth_amplicon", "plot_mosdepth_amplicon", "amplicon"),
    ):
        run = MinimalRun(Path(tmp) / name)
        markers = run.root / "markers"
        markers.mkdir()
        run.env["STUB_MARKER_DIR"] = str(markers)
        run.write_stub("Rscript", NANOPORE_PLOT_STUB, python=True)
        outdir = f"variants/bowtie2/mosdepth/{subdir}"
        rows = GENOME_BED_TEXT if subdir == "genome" else AMPLICON_BED_TEXT
        for s in ("S1", "S2"):
            run.write(f"variants/bowtie2/{s}.ivar_trim.sorted.bam", "BAM\n")
            run.write(f"variants/bowtie2/samtools_stats/{s}.sorted.bam.flagstat",
                      "0 + 0 mapped (0.00% : N/A)\n")
            write_gz(run.path(f"{outdir}/{s}.mosdepth.regions.bed.gz"), rows)
        run.write("reference/primers.collapsed.bed", "chr1\t1\t10\tamp1\n")
        wf = run.workflow([mosdepth_rule, plot_rule])
        run_ok(run, wf, "--arg", "min_mapped_reads=1000", samples="first:2")
        for rel in (
            f"{outdir}/all_samples.mosdepth.coverage.tsv",
            f"{outdir}/all_samples.mosdepth.heatmap.tsv",
            f"{outdir}/all_samples.mosdepth.heatmap.pdf",
            f"{outdir}/NO_INPUTS.txt",
        ):
            assert run.exists(rel) and run.path(rel).stat().st_size > 0, rel
        assert run.read(f"{outdir}/all_samples.mosdepth.heatmap.tsv") == "sample\tnote\n"
        header = ("chrom\tstart\tend\tcoverage\tsample\n" if subdir == "genome"
                  else "chrom\tstart\tend\tregion\tcoverage\tsample\n")
        assert run.read(f"{outdir}/all_samples.mosdepth.coverage.tsv") == header
        assert not (markers / "rscript").exists(), "stale beds reached Rscript"
        for s in ("S1", "S2"):
            assert run.exists(f"{outdir}/{s}.mosdepth.regions.bed.gz")
        print(f"PASS engine {name}: stale all-filtered beds dropped, plot sentinel emitted")

    for name, suffix, mosdepth_rule, plot_rule in (
        ("np_genome_all_filtered", "reference", "mosdepth_genome_nanopore",
         "plot_mosdepth_genome_nanopore"),
        ("np_amplicon_all_filtered", "amplicon", "mosdepth_amplicon_nanopore",
         "plot_mosdepth_amplicon_nanopore"),
    ):
        run = MinimalRun(Path(tmp) / name)
        markers = run.root / "markers"
        markers.mkdir()
        run.env["STUB_MARKER_DIR"] = str(markers)
        run.write_stub("Rscript", NANOPORE_PLOT_STUB, python=True)
        rows = GENOME_BED_TEXT if suffix == "reference" else AMPLICON_BED_TEXT
        for s in ("S1", "S2"):
            run.write(f"variants/artic_minion/{s}.primertrimmed.rg.sorted.bam", "BAM\n")
            run.write(f"variants/artic_minion/{s}.primertrimmed.rg.sorted.bam.bai", "BAI\n")
            fastq_gz(run.path(f"fastq/{s}.fastq.gz"), 20)
            run.write(f"variants/bowtie2/samtools_stats/{s}.mapped.sorted.bam.flagstat",
                      "0 + 0 mapped (0.00% : N/A)\n")
            write_gz(run.path(f"variants/mosdepth/{s}.{suffix}.regions.bed.gz"), rows)
        run.write("reference/primers.collapsed.bed", "chr1\t1\t10\tamp1\n")
        wf = run.workflow([mosdepth_rule, plot_rule])
        run_ok(run, wf, "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=5",
               "--arg", "min_mapped_reads=1", samples="first:2")
        assert not (markers / "rscript").exists(), "stale beds reached Rscript"
        if suffix == "reference":
            assert run.exists("variants/mosdepth/genome/NO_INPUTS.txt")
            assert not run.exists(
                "variants/mosdepth/genome/all_samples.reference.coverage.tsv")
        else:
            assert run.exists("variants/mosdepth/amplicon/NO_INPUTS.txt")
            assert run.read(
                "variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv") == "sample\n"
        for s in ("S1", "S2"):
            assert run.exists(f"variants/mosdepth/{s}.{suffix}.regions.bed.gz")
        assert not run.exists(f"variants/mosdepth/S1.{suffix}.mosdepth.summary.txt")
        assert not run.exists(f"variants/mosdepth/S2.{suffix}.mosdepth.summary.txt")
        print(f"PASS engine {name}: nanopore stale all-filtered sentinel parity")


def main():
    scenarios = [scenario_long_table_zero_mixed_skip,
                 scenario_long_table_all_candidates_absent,
                 scenario_additional_annotation,
                 scenario_parallel_flagstat_dependency,
                 scenario_min_guppyplex_propagation,
                 scenario_reads_count_control,
                 scenario_align_zero_mapped,
                 scenario_freyja_gates,
                 scenario_nanopore_mosdepth_outputs,
                 scenario_nanopore_plot_outputs,
                 scenario_illumina_plot_outputs,
                 scenario_plot_all_filtered]
    with tempfile.TemporaryDirectory(prefix="vr-engine-tests-") as tmp:
        for fn in scenarios:
            fn(tmp)
    print(f"ALL {len(scenarios)} engine scenario groups passed")


if __name__ == "__main__":
    main()
