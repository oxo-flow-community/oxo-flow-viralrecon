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
import io
import json
import os
import shutil
import sys
import tarfile
import tempfile
from pathlib import Path

from engine_minimal import MinimalRun
from test_rule_branch_coverage_phase2 import (
    ABACAS_STUB,
    BANDAGE_STUB,
    MAKEBLASTDB_STUB,
    QUAST_STUB,
    RSCRIPT_BASE_DENSITY_STUB,
    SAMTOOLS_FAIDX_STUB,
    SNPEFF_BUILD_STUB,
)

PHASE2_STUBS = {
    "samtools": SAMTOOLS_FAIDX_STUB,
    "snpEff": SNPEFF_BUILD_STUB,
    "makeblastdb": MAKEBLASTDB_STUB,
    "Bandage": BANDAGE_STUB,
    "quast.py": QUAST_STUB,
    "abacas.pl": ABACAS_STUB,
    "Rscript": RSCRIPT_BASE_DENSITY_STUB,
}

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


def make_tgz(path, files):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path, "w:gz") as tf:
        for name, content in files.items():
            data = content.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            info.mode = 0o644
            tf.addfile(info, io.BytesIO(data))


BEDTOOLS_ENGINE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BEDTOOLS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bedtools", *args]) + "\n")
def opt(name):
    return args[args.index(name) + 1]
fi = opt("-fi")
bed = opt("-bed")
fo = opt("-fo")
seqs = {}
cur = None
for line in open(fi):
    line = line.strip()
    if not line:
        continue
    if line.startswith(">"):
        cur = line[1:].split()[0]
        seqs[cur] = ""
    else:
        seqs[cur] += line.upper()
comp = str.maketrans("ACGT", "TGCA")
out = []
for line in open(bed):
    if not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    chrom, start, end, primer = f[0], int(f[1]), int(f[2]), f[3]
    seq = seqs[chrom][start:end]
    if "-s" in args and len(f) > 5 and f[5] == "-":
        seq = seq.translate(comp)[::-1]
    header = primer if "-nameOnly" in args else f"{chrom}:{start}-{end}"
    out.append(f">{header}\n{seq}\n")
open(fo, "w").write("".join(out))
"""

BOWTIE2_BUILD_ENGINE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_BOWTIE2_BUILD_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bowtie2-build", *args]) + "\n")
prefix = args[-1]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
for suffix in (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2",
               ".rev.1.bt2", ".rev.2.bt2"):
    open(prefix + suffix, "w").write("BT2 " + suffix + "\n")
"""

KRAKEN2_BUILD_ENGINE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_KRAKEN2_BUILD_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(args) + "\n")
if "--build" in args:
    db = args[args.index("--db") + 1]
    os.makedirs(db, exist_ok=True)
    open(os.path.join(db, "hash.k2d"), "w").write("HASH\n")
"""

MOSDEPTH_WGS_ENGINE_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["mosdepth", *args]) + "\n")
prefix = args[-2]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
open(prefix + ".mosdepth.summary.txt", "w").write(
    "chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t16\t16\t1\t0\t2\n")
open(prefix + ".mosdepth.global.dist.txt", "w").write("0\t1.00\n")
open(prefix + ".per-base.bed.gz", "wb").write(gzip.compress(b"chr1\t1\t10\t5\n"))
open(prefix + ".regions.bed.gz", "wb").write(gzip.compress(b"chr1\t1\t10\t5\n"))
"""

PANGOLIN_UPDATE_ENGINE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({
            "args": args,
            "XDG_CACHE_HOME": os.environ.get("XDG_CACHE_HOME"),
        }) + "\n")
datadir = args[args.index("--datadir") + 1]
os.makedirs(datadir, exist_ok=True)
open(os.path.join(datadir, "pangolin_data.csv"), "w").write(
    "lineage,description\nB.1,stub\n")
"""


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
    csv = ",B.1\n0.025,1.0\n0.5,1.0\n0.975,1.0\n"
    open(base + "_lineages.csv", "w").write(csv)
    open(base + "_summarized.csv", "w").write(csv)
    open(base + "_lineages.pdf", "w").write("%PDF-1.4\n%%EOF\n")
    open(base + "_summarized.pdf", "w").write("%PDF-1.4\n%%EOF\n")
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


FREYJA_IVAR_HEADER = (
    "REGION\tPOS\tREF\tALT\tREF_DP\tREF_RV\tREF_QUAL\tALT_DP\tALT_RV\t"
    "ALT_QUAL\tALT_FREQ\tTOTAL_DP\tPVAL\tPASS\tGFF_FEATURE\tREF_CODON\t"
    "REF_AA\tALT_CODON\tALT_AA\tPOS_AA"
)
# Real iVar rows carry numeric POS/ALT_FREQ and a PASS flag; Freyja reads
# ALT_FREQ of every row and ignores PASS. Mutation keys are REF+POS+ALT.
FREYJA_PASS_ROW = (
    "NC_045512.2\t5941\tG\tT\t27\t9\t34\t2\t1\t36\t0.0740741\t"
    "29\t0.01\tTRUE\tNA\tNA\tNA\tNA\tNA\tNA"
)
FREYJA_FAIL_ROW = (
    "NC_045512.2\t241\tC\tT\t27\t9\t34\t1\t0\t36\t0.0357143\t"
    "28\t0.5\tFALSE\tNA\tNA\tNA\tNA\tNA\tNA"
)


def setup_freyja_case(run, platform, mapped=100, reads=20):
    run.write_stub("freyja", FREYJA_STUB, python=True)
    run.write("variants/freyja/variants/S1.variants.tsv",
              FREYJA_IVAR_HEADER + "\n" + FREYJA_PASS_ROW + "\n" + FREYJA_FAIL_ROW + "\n")
    run.write("variants/freyja/variants/S1.depth.tsv", "depth\n1\n")
    run.write("reference/freyja_barcodes.csv",
              ",G5941T,T326C\nB.1.1.7,1.0,0.0\n")
    run.write("reference/freyja_lineages.json",
              '[{"name": "B.1.1.7", "pango_descendants": ["B.1.1.7"], '
              '"who_name": "Alpha"}]\n')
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
        boot = (run.exists("variants/freyja/bootstrap/S1_lineages.csv") and
                run.exists("variants/freyja/bootstrap/S1_summarized.csv") and
                run.exists("variants/freyja/bootstrap/S1_lineages.pdf") and
                run.exists("variants/freyja/bootstrap/S1_summarized.pdf"))
        marker = run.exists("markers/freyja")
        marker_text = run.read("markers/freyja") if marker else ""
        if expected == "both":
            assert demix and boot and marker, (name, demix, boot, marker)
            assert "demix" in marker_text and "boot" in marker_text, marker_text
            demix_body = run.read("variants/freyja/demix/S1.tsv")
            assert "lineages\tB.1\n" in demix_body, demix_body
            assert "abundances\t1.00000000\n" in demix_body, demix_body
            for name_csv in ("S1_lineages.csv", "S1_summarized.csv"):
                body = run.read("variants/freyja/bootstrap/" + name_csv)
                assert body.startswith(",B.1\n"), body
                assert "\n0.5,1.0\n" in body, body
            assert run.read("variants/freyja/bootstrap/S1_lineages.pdf").startswith("%PDF-")
            assert run.read("variants/freyja/bootstrap/S1_summarized.pdf").startswith("%PDF-")
        elif expected == "demix_only":
            assert demix and not boot and marker, (name, demix, boot, marker)
            assert "demix" in marker_text and "boot" not in marker_text, marker_text
        else:
            assert not demix and not boot and not marker, (name, demix, boot, marker)
        print(f"PASS engine Freyja {name}: {expected}")

    def freyja_args(updated):
        if updated:
            return ["--arg", "freyja_barcodes=", "--arg", "freyja_lineages=",
                    "--arg", "freyja_db_name=reference/freyja_db"]
        return ["--arg", "freyja_barcodes=reference/freyja_barcodes.csv",
                "--arg", "freyja_lineages=reference/freyja_lineages.json"]

    # Real iVar output can have PASS=FALSE on every row; Freyja ignores PASS
    # and uses ALT_FREQ of every row, so an all-FALSE TSV must still run
    # (regression for the live fixture failure under the old PASS==TRUE gate).
    fail_g5941t = FREYJA_PASS_ROW.replace("\tTRUE\t", "\tFALSE\t", 1)
    assert "\tFALSE\t" in fail_g5941t
    for updated in (False, True):
        name = "illumina_all_false_pass_updated" if updated else "illumina_all_false_pass"
        run = MinimalRun(tmp / name)
        markers = setup_freyja_case(run, "illumina", mapped=100, reads=20)
        run.write("variants/freyja/variants/S1.variants.tsv",
                  FREYJA_IVAR_HEADER + "\n" + fail_g5941t + "\n" + FREYJA_FAIL_ROW + "\n")
        names = (["freyja_demix_updated", "freyja_boot_updated"] if updated
                 else ["freyja_demix", "freyja_boot"])
        wf = run.workflow(names, strip_depends=True)
        args = ["--arg", "min_mapped_reads=1"] + freyja_args(updated)
        run_ok(run, wf, *args, samples="first:1")
        assert run.exists("variants/freyja/demix/S1.tsv"), name
        assert run.exists("variants/freyja/bootstrap/S1_lineages.csv"), name
        marker_text = markers.joinpath("freyja").read_text()
        assert "demix" in marker_text and "boot" in marker_text, marker_text
        print(f"PASS engine Freyja {name}: all-FALSE PASS rows still run")

    # Header-only or non-numeric TSV has no usable variant row; real Freyja
    # returns rc=0 with a spurious lineage call, so the rules fail closed
    # before invoking it (stale outputs cleared, no stub call).
    for updated in (False, True):
        for label, tsv in (
            ("empty", FREYJA_IVAR_HEADER + "\n"),
            ("nonnumeric", FREYJA_IVAR_HEADER + "\n" + "\t".join(["x"] * 20) + "\n"),
        ):
            name = f"illumina_{label}_updated" if updated else f"illumina_{label}"
            run = MinimalRun(tmp / name)
            markers = setup_freyja_case(run, "illumina", mapped=100, reads=20)
            run.write("variants/freyja/variants/S1.variants.tsv", tsv)
            run.write("variants/freyja/demix/S1.tsv", "STALE\n")
            run.write("variants/freyja/bootstrap/S1_lineages.csv", "STALE\n")
            names = (["freyja_demix_updated", "freyja_boot_updated"] if updated
                     else ["freyja_demix", "freyja_boot"])
            wf = run.workflow(names, strip_depends=True)
            args = ["--arg", "min_mapped_reads=1"] + freyja_args(updated)
            run_fail(run, wf, *args, samples="first:1")
            assert not run.exists("variants/freyja/demix/S1.tsv"), name
            assert not run.exists("variants/freyja/bootstrap/S1_lineages.csv"), name
            assert not run.exists("variants/freyja/bootstrap/S1_summarized.csv"), name
            assert not markers.joinpath("freyja").exists(), name
            print(f"PASS engine Freyja {name}: no usable variant rows fail closed")

    # CSV barcode table whose mutation columns overlap no variant row must
    # fail closed before Freyja (real Freyja returns a spurious lineage call
    # on an empty overlap).
    run = MinimalRun(tmp / "illumina_no_barcode_overlap")
    markers = setup_freyja_case(run, "illumina", mapped=100, reads=20)
    run.write("variants/freyja/variants/S1.variants.tsv",
              FREYJA_IVAR_HEADER + "\n" + FREYJA_FAIL_ROW + "\n")
    run.write("reference/freyja_barcodes.csv",
              ",A100G,C999T\nB.1.1.7,1.0,0.0\n")
    wf = run.workflow(["freyja_demix", "freyja_boot"], strip_depends=True)
    run_fail(run, wf, "--arg", "min_mapped_reads=1",
             "--arg", "freyja_barcodes=reference/freyja_barcodes.csv",
             "--arg", "freyja_lineages=reference/freyja_lineages.json",
             samples="first:1")
    assert not run.exists("variants/freyja/demix/S1.tsv")
    assert not run.exists("variants/freyja/bootstrap/S1_lineages.csv")
    assert not markers.joinpath("freyja").exists()
    print("PASS engine Freyja illumina_no_barcode_overlap: no barcode overlap fails closed")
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
                f"variants/bowtie2/mosdepth/_work/{subdir}/{s}.regions.bed.gz"), rows)
            run.write(
                f"variants/bowtie2/mosdepth/_work/{subdir}/{s}.mosdepth.summary.txt",
                "chrom\tlength\tbases\tmean\tmin\tmax\n"
                "chr1\t400\t200\t0.5\t0\t5\n")
            m = 5000 if mapped is None else mapped.get(s, 5000)
            run.write(f"variants/bowtie2/samtools_stats/{s}.sorted.bam.flagstat",
                      f"{m} + 0 mapped (100.00% : N/A)\n")
        return run, markers

    # Production 4-column genome beds: Rscript runs with upstream names and
    # suffix; output directory holds real per-sample coverage + summaries and
    # no heatmap sentinel (upstream emits no heatmap for the 4-column shape).
    run, markers = make_run("ill_genome_plot", "genome", GENOME_BED_TEXT)
    run_ok(run, run.workflow(["plot_mosdepth_genome"]), samples="first:2")
    assert (markers / "rscript").exists(), "Rscript was not invoked"
    rargs = (markers / "rscript").read_text()
    assert len(rargs.strip().splitlines()) == 1, rargs
    assert "_work/genome/S1.regions.bed.gz" in rargs
    assert "_work/genome/S2.regions.bed.gz" in rargs
    assert "--input_suffix .regions.bed.gz" in rargs
    assert "--output_suffix mosdepth" in rargs
    outdir = run.path("variants/bowtie2/mosdepth/genome")
    cov = run.read("variants/bowtie2/mosdepth/genome/all_samples.mosdepth.coverage.tsv")
    assert cov.startswith("chrom\tstart\tend\tcoverage\tsample\n"), cov
    assert "chr1\t1\t200\t5\tS1" in cov
    assert "chr1\t201\t400\t7\tS2" in cov
    assert "S1.mosdepth" not in cov
    assert not (outdir / "all_samples.mosdepth.heatmap.tsv").exists()
    assert not (outdir / "all_samples.mosdepth.heatmap.pdf").exists()
    assert not (outdir / "NO_INPUTS.txt").exists()
    for s in ("S1", "S2"):
        assert (outdir / f"{s}.mosdepth.coverage.tsv").stat().st_size > 0
        assert (outdir / f"{s}.mosdepth.coverage.pdf").stat().st_size > 0
        assert (outdir / f"{s}.mosdepth.summary.txt").read_text().startswith("chrom\t")
    print("PASS engine Illumina genome plot upstream names + per-sample outputs")

    # Production 5-column amplicon beds: real heatmap data published.
    run2, markers2 = make_run("ill_amplicon_plot", "amplicon", AMPLICON_BED_TEXT)
    run_ok(run2, run2.workflow(["plot_mosdepth_amplicon"]), samples="first:2")
    rargs2 = (markers2 / "rscript").read_text()
    assert len(rargs2.strip().splitlines()) == 1, rargs2
    assert "_work/amplicon/S1.regions.bed.gz" in rargs2
    assert "--input_suffix .regions.bed.gz" in rargs2
    assert "--output_suffix mosdepth" in rargs2
    cov2 = run2.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.coverage.tsv")
    assert "chr1\t1\t10\tamp1\t5\tS1" in cov2
    ht = run2.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.heatmap.tsv")
    assert "sample\tamp1\tamp2" in ht and "S1\t" in ht and "S1.mosdepth" not in ht
    assert run2.read(
        "variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.heatmap.pdf").startswith("%PDF-")
    for s in ("S1", "S2"):
        assert run2.exists(f"variants/bowtie2/mosdepth/amplicon/{s}.mosdepth.coverage.tsv")
        assert run2.exists(f"variants/bowtie2/mosdepth/amplicon/{s}.mosdepth.coverage.pdf")
        assert run2.exists(f"variants/bowtie2/mosdepth/amplicon/{s}.mosdepth.summary.txt")
    print("PASS engine Illumina amplicon plot upstream names + real heatmap")

    # Sample subset: S2 production bed on disk must not leak.
    run3, markers3 = make_run("ill_amplicon_subset", "amplicon", AMPLICON_BED_TEXT)
    run_ok(run3, run3.workflow(["plot_mosdepth_amplicon"]), samples="first:1")
    rargs3 = (markers3 / "rscript").read_text()
    assert "_work/amplicon/S1.regions.bed.gz" in rargs3
    assert "S2.regions.bed.gz" not in rargs3
    cov3 = run3.read("variants/bowtie2/mosdepth/amplicon/all_samples.mosdepth.coverage.tsv")
    assert "\tS1\n" in cov3 and "\tS2\n" not in cov3
    assert run3.exists("variants/bowtie2/mosdepth/amplicon/S1.mosdepth.summary.txt")
    assert not run3.exists("variants/bowtie2/mosdepth/amplicon/S2.mosdepth.summary.txt")
    print("PASS engine Illumina plot selected-sample filter")

    # min_mapped_reads gate: S2 below threshold dropped, S1 published.
    run4, markers4 = make_run("ill_genome_gate", "genome", GENOME_BED_TEXT,
                              mapped={"S1": 5000, "S2": 0})
    run_ok(run4, run4.workflow(["plot_mosdepth_genome"]), samples="first:2")
    rargs4 = (markers4 / "rscript").read_text()
    assert "_work/genome/S1.regions.bed.gz" in rargs4
    assert "S2.regions.bed.gz" not in rargs4
    cov4 = run4.read("variants/bowtie2/mosdepth/genome/all_samples.mosdepth.coverage.tsv")
    assert "\tS1\n" in cov4 and "\tS2\n" not in cov4
    assert not run4.exists("variants/bowtie2/mosdepth/genome/S2.mosdepth.summary.txt")
    print("PASS engine Illumina plot min_mapped_reads gate filter")

    # All gate-failed with stale production beds: no Rscript and an empty
    # output directory (upstream channel empty); stale _work beds remain and
    # are ignored; no sentinel files are written.
    run5, markers5 = make_run("ill_amplicon_all_gate", "amplicon", AMPLICON_BED_TEXT,
                              mapped={"S1": 0, "S2": 0})
    run_ok(run5, run5.workflow(["plot_mosdepth_amplicon"]), samples="first:2")
    assert not (markers5 / "rscript").exists(), "stale beds reached Rscript"
    outdir5 = run5.path("variants/bowtie2/mosdepth/amplicon")
    assert outdir5.is_dir() and list(outdir5.iterdir()) == [], list(outdir5.iterdir())
    assert run5.exists("variants/bowtie2/mosdepth/_work/amplicon/S1.regions.bed.gz")
    print("PASS engine Illumina stale gate-failed beds leave empty output dir")


def _engine_pruned_rule(run, rule):
    """True when the engine removed a rule as unreachable (runtime-gate
    propagation). Engine 0.38.1 evaluates relative runtime-reader when
    conditions against the run workdir at plan time and prunes downstream
    rules whose upstream is when-gated false; older engines defer those
    gates and run the statically-gated plot rule to its empty-channel
    sentinel path. The scenario asserts the contract for either behavior."""
    log = run.root / ".oxo-flow" / "logs" / "oxo-flow.log"
    if not log.exists():
        return False
    text = log.read_text(errors="replace")
    return f"rule '{rule}' is unreachable" in text


def scenario_plot_all_filtered(tmp):
    """All samples fail min_mapped_reads: mosdepth rules are skipped by their
    runtime gates. Engines that defer runtime readers still run the
    statically-gated plot rules, which must leave an empty output directory
    (upstream channel empty; no sentinel files) instead of failing; engines
    that propagate runtime gates prune the plot rules entirely. Stale
    production beds from an earlier run are present and must be ignored."""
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
        workdir = f"variants/bowtie2/mosdepth/_work/{subdir}"
        rows = GENOME_BED_TEXT if subdir == "genome" else AMPLICON_BED_TEXT
        for s in ("S1", "S2"):
            run.write(f"variants/bowtie2/{s}.analysis.sorted.bam", "BAM\n")
            run.write(f"variants/bowtie2/samtools_stats/{s}.sorted.bam.flagstat",
                      "0 + 0 mapped (0.00% : N/A)\n")
            write_gz(run.path(f"{workdir}/{s}.regions.bed.gz"), rows)
            run.write(f"{workdir}/{s}.mosdepth.summary.txt",
                      "chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t400\t0\t0\t0\t0\n")
        run.write("reference/primers.collapsed.bed", "chr1\t1\t10\tamp1\n")
        wf = run.workflow([mosdepth_rule, plot_rule])
        run_ok(run, wf, "--arg", "min_mapped_reads=1000", samples="first:2")
        pruned = _engine_pruned_rule(run, plot_rule)
        stale_outputs = (
            f"{outdir}/all_samples.mosdepth.coverage.tsv",
            f"{outdir}/all_samples.mosdepth.heatmap.tsv",
            f"{outdir}/all_samples.mosdepth.heatmap.pdf",
            f"{outdir}/NO_INPUTS.txt",
        )
        for rel in stale_outputs:
            assert not run.exists(rel), rel
        if pruned:
            assert not run.exists(outdir)
        else:
            assert run.path(outdir).is_dir(), outdir
            assert list(run.path(outdir).iterdir()) == [], list(run.path(outdir).iterdir())
        assert not (markers / "rscript").exists(), "stale beds reached Rscript"
        for s in ("S1", "S2"):
            assert run.exists(f"{workdir}/{s}.regions.bed.gz")
        mode = "plot rule pruned" if pruned else "empty output dir"
        print(f"PASS engine {name}: stale all-filtered beds dropped, {mode}")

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
        pruned = _engine_pruned_rule(run, plot_rule)
        if pruned:
            assert not run.exists("variants/mosdepth/genome/NO_INPUTS.txt")
            assert not run.exists("variants/mosdepth/amplicon/NO_INPUTS.txt")
            assert not run.exists("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv")
        elif suffix == "reference":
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
        mode = "plot rule pruned" if pruned else "sentinel parity"
        print(f"PASS engine {name}: nanopore stale all-filtered {mode}")


def scenario_reference_prep_gates(tmp):
    tmp = Path(tmp) / "prep_gates"
    gz_cases = {
        "reference/genome.fa.gz": (
            ">chr1\nACGTACGTAC\n", "reference/genome.fa"),
        "reference/genome.gff.gz": (
            "##gff-version 3\nchr1\tx\tgene\t1\t4\t.\t+\t.\tID=g1\n",
            "reference/genome.gff"),
        "reference/primers.bed.gz": (
            "chr1\t0\t4\tp1\t0\t+\n", "reference/primers.bed"),
    }
    args = [
        "--arg", "fasta=reference/genome.fa.gz",
        "--arg", "gff=reference/genome.gff.gz",
        "--arg", "primer_bed=reference/primers.bed.gz",
    ]
    names = ["gunzip_fasta", "gunzip_gff", "gunzip_primer_bed"]

    run = MinimalRun(tmp / "gz_enabled")
    for rel, (text, out_rel) in gz_cases.items():
        write_gz(run.path(rel), text)
        if run.exists(out_rel):
            run.path(out_rel).unlink()
    wf = run.workflow(names)
    run_ok(run, wf, *args, "--arg", "fasta_ends_gz=true",
           "--arg", "gff_ends_gz=true", "--arg", "primer_bed_ends_gz=true",
           samples="first:1")
    for rel, (text, out_rel) in gz_cases.items():
        assert run.exists(out_rel), out_rel
        assert run.read(out_rel) == text, (out_rel, run.read(out_rel))
    print("PASS engine gunzip_* enabled: decompressed gz references")

    off = MinimalRun(tmp / "gz_disabled")
    for rel, (text, out_rel) in gz_cases.items():
        write_gz(off.path(rel), text)
        if off.exists(out_rel):
            off.path(out_rel).unlink()
    wf = off.workflow(names)
    run_ok(off, wf, *args, samples="first:1")
    for rel, (text, out_rel) in gz_cases.items():
        assert not off.exists(out_rel), out_rel
    print("PASS engine gunzip_* gates off by default: rules skipped")

    run = MinimalRun(tmp / "untar_single")
    make_tgz(run.path("reference/k2_single.tar.gz"), {
        "human/hash.k2d": "HASH\n",
        "human/taxo.k2d": "TAXO\n",
    })
    run.write("reference/kraken2_db/stale.k2d", "STALE\n")
    wf = run.workflow(["untar_kraken2_db"])
    run_ok(run, wf, "--arg", "kraken2_db=reference/k2_single.tar.gz",
           samples="first:1")
    assert run.read("reference/kraken2_db/hash.k2d") == "HASH\n"
    assert run.read("reference/kraken2_db/taxo.k2d") == "TAXO\n"
    assert not run.exists("reference/kraken2_db/human/hash.k2d")
    assert not run.exists("reference/kraken2_db/stale.k2d")
    print("PASS engine untar_kraken2_db single-top-dir strip + stale clear")

    run = MinimalRun(tmp / "untar_multi")
    make_tgz(run.path("reference/k2_multi.tar.gz"), {
        "db1/hash.k2d": "H1\n",
        "db2/taxo.k2d": "T2\n",
    })
    wf = run.workflow(["untar_kraken2_db"])
    run_ok(run, wf, "--arg", "kraken2_db=reference/k2_multi.tar.gz",
           samples="first:1")
    assert run.read("reference/kraken2_db/db1/hash.k2d") == "H1\n"
    assert run.read("reference/kraken2_db/db2/taxo.k2d") == "T2\n"
    assert not run.exists("reference/kraken2_db/hash.k2d")
    print("PASS engine untar_kraken2_db multi-top-dir structure preserved")

    run = MinimalRun(tmp / "kraken2_build")
    log = run.root / "kraken2_build.log"
    run.env["STUB_KRAKEN2_BUILD_LOG"] = str(log)
    run.write_stub("kraken2-build", KRAKEN2_BUILD_ENGINE_STUB, python=True)
    wf = run.workflow(["kraken2_build"])
    run_ok(run, wf, "--arg", "kraken2_db=", samples="first:1")
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    assert calls == [
        ["--db", "reference/kraken2_db", "--threads", "1",
         "--download-taxonomy"],
        ["--db", "reference/kraken2_db", "--threads", "1",
         "--download-library", "human"],
        ["--db", "reference/kraken2_db", "--threads", "1", "--build"],
    ], calls
    assert run.exists("reference/kraken2_db/hash.k2d")
    print("PASS engine kraken2_build default database name when kraken2_db empty")

    off = MinimalRun(tmp / "kraken2_build_skip")
    off.env["STUB_KRAKEN2_BUILD_LOG"] = str(off.root / "kraken2_build.log")
    off.write_stub("kraken2-build", KRAKEN2_BUILD_ENGINE_STUB, python=True)
    wf = off.workflow(["kraken2_build"])
    run_ok(off, wf, samples="first:1")
    assert not off.exists("kraken2_build.log")
    print("PASS engine kraken2_build gate skipped when kraken2_db is set")


def scenario_index_and_mosdepth_wgs_gates(tmp):
    tmp = Path(tmp) / "index_wgs"
    run = MinimalRun(tmp / "primer_index_enabled")
    # The two rules run in parallel; give each tool its own append-only log so
    # exact argument assertions never depend on rule completion order.
    bedtools_log = run.root / "bedtools.log"
    bowtie2_log = run.root / "bowtie2_build.log"
    run.env["STUB_BEDTOOLS_LOG"] = str(bedtools_log)
    run.env["STUB_BOWTIE2_BUILD_LOG"] = str(bowtie2_log)
    run.write_stub("bedtools", BEDTOOLS_ENGINE_STUB, python=True)
    run.write_stub("bowtie2-build", BOWTIE2_BUILD_ENGINE_STUB, python=True)
    run.write("reference/genome.fa", ">chr1\nAAAACCCCGGGGTTTT\n")
    run.write("reference/primers.bed",
              "chr1\t0\t4\tp1\t0\t+\nchr1\t4\t8\tp2\t0\t-\n")
    wf = run.workflow(["get_primer_fasta", "build_bowtie2_index"])
    run_ok(run, wf, samples="first:1")
    assert run.read("reference/primers.fa") == ">p1\nAAAA\n>p2\nGGGG\n"
    index_outputs = [
        f"reference/bowtie2/genome.fa{suffix}" for suffix in
        (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2")
    ]
    for rel in index_outputs:
        assert run.exists(rel) and run.path(rel).stat().st_size > 0, rel
    bedtools_calls = [
        json.loads(line) for line in bedtools_log.read_text().splitlines()
    ]
    assert bedtools_calls == [[
        "bedtools", "getfasta", "-s", "-nameOnly",
        "-fi", "reference/genome.fa", "-bed", "reference/primers.bed",
        "-fo", "reference/primers.fa",
    ]], bedtools_calls
    bowtie2_calls = [
        json.loads(line) for line in bowtie2_log.read_text().splitlines()
    ]
    assert bowtie2_calls == [[
        "bowtie2-build", "--seed", "1", "--threads", "1",
        "reference/genome.fa", "reference/bowtie2/genome.fa",
    ]], bowtie2_calls
    print("PASS engine get_primer_fasta + build_bowtie2_index enabled")

    off = MinimalRun(tmp / "primer_index_off")
    off_bedtools_log = off.root / "bedtools.log"
    off_bowtie2_log = off.root / "bowtie2_build.log"
    off.env["STUB_BEDTOOLS_LOG"] = str(off_bedtools_log)
    off.env["STUB_BOWTIE2_BUILD_LOG"] = str(off_bowtie2_log)
    off.write_stub("bedtools", BEDTOOLS_ENGINE_STUB, python=True)
    off.write_stub("bowtie2-build", BOWTIE2_BUILD_ENGINE_STUB, python=True)
    wf = off.workflow(["get_primer_fasta", "build_bowtie2_index"])
    run_ok(off, wf, "--arg", "skip_cutadapt=true", "--arg", "skip_variants=true",
           samples="first:1")
    assert not off.exists("reference/primers.fa")
    for rel in index_outputs:
        assert not off.exists(rel), rel
    assert not off_bedtools_log.exists()
    assert not off_bowtie2_log.exists()
    print("PASS engine primer/index rules skipped by skip_cutadapt/skip_variants")

    wgs_outputs = [
        "variants/bowtie2/mosdepth/_work/genome/S1.mosdepth.summary.txt",
        "variants/bowtie2/mosdepth/_work/genome/S1.mosdepth.global.dist.txt",
        "variants/bowtie2/mosdepth/_work/genome/S1.per-base.bed.gz",
        "variants/bowtie2/mosdepth/_work/genome/S1.regions.bed.gz",
    ]

    def wgs_run(name):
        r = MinimalRun(tmp / name)
        r.env["STUB_ARGS_LOG"] = str(r.root / "mosdepth.log")
        r.write_stub("mosdepth", MOSDEPTH_WGS_ENGINE_STUB, python=True)
        r.write("variants/bowtie2/S1.analysis.sorted.bam", "BAM\n")
        return r

    run = wgs_run("wgs_enabled")
    run.write("variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat",
              "101 + 0 mapped (100.00% : N/A)\n")
    wf = run.workflow(["mosdepth_genome_wgs"])
    run_ok(run, wf, "--arg", "protocol=metagenomic",
           "--arg", "min_mapped_reads=100", samples="first:1")
    for rel in wgs_outputs:
        assert run.exists(rel) and run.path(rel).stat().st_size > 0, rel
    calls = [json.loads(line) for line in
             (run.root / "mosdepth.log").read_text().splitlines()]
    assert len(calls) == 1, calls
    call = calls[0]
    assert call[:6] == [
        "mosdepth", "--threads", "1", "--fast-mode", "--by", "200",
    ], call
    assert call[6].endswith("/S1") and "mosdepth_genome_wgs_S1." in call[6], call
    assert call[7:] == ["variants/bowtie2/S1.analysis.sorted.bam"], call
    print("PASS engine mosdepth_genome_wgs metagenomic enabled")

    gate_cases = [
        ("wgs_equal_threshold", "metagenomic", 100, []),
        ("wgs_amplicon", "amplicon", 500, []),
        ("wgs_skip_mosdepth", "metagenomic", 500,
         ["--arg", "skip_mosdepth=true"]),
        ("wgs_skip_variants", "metagenomic", 500,
         ["--arg", "skip_variants=true"]),
    ]
    for name, protocol, mapped, extra in gate_cases:
        r = wgs_run(name)
        r.write("variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat",
                f"{mapped} + 0 mapped (100.00% : N/A)\n")
        wf = r.workflow(["mosdepth_genome_wgs"])
        run_ok(r, wf, "--arg", f"protocol={protocol}",
               "--arg", "min_mapped_reads=100", *extra, samples="first:1")
        for rel in wgs_outputs:
            assert not r.exists(rel), (name, rel)
        assert not r.exists("mosdepth.log"), name
        print(f"PASS engine mosdepth_genome_wgs gate skip: {name}")


def scenario_pangolin_update_and_nextclade_clade(tmp):
    tmp = Path(tmp) / "pango_nextclade"
    run = MinimalRun(tmp / "pango_update")
    log = run.root / "pangolin.log"
    run.env["STUB_ARGS_LOG"] = str(log)
    run.write_stub("pangolin", PANGOLIN_UPDATE_ENGINE_STUB, python=True)
    run.write("reference/pangolin_db/stale.txt", "STALE\n")
    wf = run.workflow(["pangolin_updatedata"])
    run_ok(run, wf, "--arg", "pango_database=", samples="first:1")
    assert run.read("reference/pangolin_db/pangolin_data.csv") == (
        "lineage,description\nB.1,stub\n")
    assert not run.exists("reference/pangolin_db/stale.txt")
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    assert calls == [{
        "args": ["--update-data", "--threads", "1",
                 "--datadir", "reference/pangolin_db"],
        "XDG_CACHE_HOME": "/tmp/.cache",
    }], calls
    print("PASS engine pangolin_updatedata update-data args + stale clear")

    for name, extra in (
        ("pango_default_db", []),
        ("pango_skip_flag", ["--arg", "pango_database=",
                             "--arg", "skip_pangolin=true"]),
        ("pango_skip_consensus", ["--arg", "pango_database=",
                                  "--arg", "skip_consensus=true"]),
    ):
        off = MinimalRun(tmp / name)
        off.env["STUB_ARGS_LOG"] = str(off.root / "pangolin.log")
        off.write_stub("pangolin", PANGOLIN_UPDATE_ENGINE_STUB, python=True)
        wf = off.workflow(["pangolin_updatedata"])
        run_ok(off, wf, *extra, samples="first:1")
        assert not off.exists("pangolin.log"), name
        assert not off.exists("reference/pangolin_db"), name
        print(f"PASS engine pangolin_updatedata gate skip: {name}")

    clade_dir = "variants/ivar/consensus/bcftools/nextclade"
    out = f"{clade_dir}/nextclade_clade_mqc.tsv"
    run = MinimalRun(tmp / "clade_enabled")
    run.write(f"{clade_dir}/S1.csv",
              "seqName;clade;nextclade_pango\nS1;20I (Alpha, V1);B.1\n")
    run.write(f"{clade_dir}/S2.csv", "seqName;clade\nS2;\n")
    run.write(out, "Sample\tclade\nSTALE\tSTALE\n")
    wf = run.workflow(["nextclade_clade_mqc"])
    run_ok(run, wf, samples="first:2")
    assert run.read(out) == "Sample\tclade\nS1\t20I (Alpha, V1)\nS2\t\n", (
        run.read(out))
    print("PASS engine nextclade_clade_mqc semicolon CSV + empty clade")

    for flag in ("skip_nextclade", "skip_consensus"):
        off = MinimalRun(tmp / f"clade_skip_{flag}")
        off.write(f"{clade_dir}/S1.csv", "seqName;clade\nS1;20I\n")
        wf = off.workflow(["nextclade_clade_mqc"])
        run_ok(off, wf, "--arg", f"{flag}=true", samples="first:1")
        assert not off.exists(out), flag
        print(f"PASS engine nextclade_clade_mqc gate skip: {flag}")


def phase2_run(tmp, name):
    run = MinimalRun(Path(tmp) / name)
    run.path("tmp").mkdir()
    run.env["TMPDIR"] = str(run.path("tmp"))
    run.write("reference/genome.fa", ">chr1\nACGTACGTAC\n>chr2\nTTTT\n")
    run.write("reference/genome.gff",
              "##gff-version 3\nchr1\tx\tgene\t1\t4\t.\t+\t.\tID=g1\n")
    return run


def phase2_stub(run, *names):
    log = run.root / "stub.log"
    run.env["STUB_ARGS_LOG"] = str(log)
    for name in names:
        run.write_stub(name, PHASE2_STUBS[name], python=True)
    return log


def phase2_calls(log):
    return [json.loads(line) for line in log.read_text().splitlines()]


def phase2_scratch_clean(run):
    assert list(run.path("tmp").iterdir()) == [], (
        "scratch leftover", sorted(p.name for p in run.path("tmp").iterdir()))
    dot_tmp = run.path(".tmp")
    if dot_tmp.exists():
        assert list(dot_tmp.iterdir()) == [], (
            "dot scratch leftover", sorted(p.name for p in dot_tmp.iterdir()))


def phase2_assembly_inputs(run, samples=("S1",)):
    for s in samples:
        gfa = "H\tVN:Z:1.0\nS\t1\tACGT\n"
        fa = f">c_{s}\nACGTACGTAC\n"
        write_gz(run.path(f"assembly/spades/rnaviral/{s}.scaffolds.fa.gz"), fa)
        write_gz(run.path(f"assembly/spades/rnaviral/{s}.assembly.gfa.gz"), gfa)
        write_gz(run.path(f"assembly/unicycler/{s}.scaffolds.fa.gz"), fa)
        write_gz(run.path(f"assembly/unicycler/{s}.assembly.gfa.gz"), gfa)
        run.write(f"assembly/minia/{s}.contigs.fa", fa)


def scenario_reference_and_assembly_rules(tmp):
    tmp = Path(tmp) / "phase2_ref_assembly"

    run = phase2_run(tmp, "prepare_genome")
    log = phase2_stub(run, "samtools")
    run_ok(run, run.workflow(["prepare_genome"]), samples="first:1")
    assert run.read("reference/genome.fa.fai") == (
        "chr1\t10\t6\t10\t11\nchr2\t4\t23\t4\t5\n")
    assert run.read("reference/genome.sizes") == "chr1\t10\nchr2\t4\n"
    calls = phase2_calls(log)
    assert len(calls) == 1 and calls[0]["args"] == [
        "faidx", "reference/genome.fa"], calls
    phase2_scratch_clean(run)
    print("PASS engine prepare_genome exact index/sizes")

    run = phase2_run(tmp, "build_snpeff_db")
    log = phase2_stub(run, "snpEff")
    run_ok(run, run.workflow(["build_snpeff_db"]), samples="first:1")
    assert run.read("reference/snpeff.config") == "genome.genome : genome\n"
    assert run.read(
        "reference/snpeff_db/genome/snpEffectPredictor.bin") == "PREDICTOR\tgenome\n"
    assert os.path.realpath(run.path("reference/snpeff_db/genome/genes.gff")) == \
        os.path.realpath(run.path("reference/genome.gff"))
    assert os.path.realpath(run.path("reference/snpeff_db/genomes/genome.fa")) == \
        os.path.realpath(run.path("reference/genome.fa"))
    args = phase2_calls(log)[0]["args"]
    assert args[0].startswith("-Xmx") and args[0].endswith("m"), args
    assert args[1] == "build" and "-gff3" in args and args[-1] == "genome", args
    phase2_scratch_clean(run)
    print("PASS engine build_snpeff_db symlinked GFF3 database")

    for flag in ("skip_snpeff=true", "skip_variants=true"):
        off = phase2_run(tmp, f"build_snpeff_db_{flag.split('=')[0]}")
        off_log = phase2_stub(off, "snpEff")
        run_ok(off, off.workflow(["build_snpeff_db"]),
               "--arg", flag, samples="first:1")
        assert not off.exists("reference/snpeff_db"), flag
        assert not off.exists("reference/snpeff.config"), flag
        assert not off_log.exists(), flag
        print(f"PASS engine build_snpeff_db gate skip: {flag}")

    run = phase2_run(tmp, "make_blast_db")
    log = phase2_stub(run, "makeblastdb")
    run_ok(run, run.workflow(["make_blast_db"]), samples="first:1")
    assert run.read("reference/blastdb/genome.fa.nin") == "NIN\t2\t14\n"
    assert run.read("reference/blastdb/genome.fa.nsq") == "NSQ\t14\n"
    assert run.read("reference/blastdb/genome.fa.nhr") == "NHR\t2\n"
    assert run.exists("reference/blastdb/genome.fa.ndb")
    args = phase2_calls(log)[0]["args"]
    assert args[args.index("-in") + 1] == "reference/genome.fa", args
    assert args[args.index("-dbtype") + 1] == "nucl", args
    assert "-parse_seqids" in args, args
    out = args[args.index("-out") + 1]
    assert os.path.realpath(os.path.dirname(out)).startswith(
        os.path.realpath(run.path("tmp"))), out
    phase2_scratch_clean(run)
    print("PASS engine make_blast_db exact BLAST nucleotide database")

    for flag in ("skip_blast=true", "skip_assembly=true", "platform=nanopore"):
        off = phase2_run(tmp, "make_blast_db_" + flag.split("=")[0])
        off_log = phase2_stub(off, "makeblastdb")
        run_ok(off, off.workflow(["make_blast_db"]),
               "--arg", flag, samples="first:1")
        assert not off.exists("reference/blastdb"), flag
        assert not off_log.exists(), flag
        print(f"PASS engine make_blast_db gate skip: {flag}")

    run = phase2_run(tmp, "bandage")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "Bandage")
    run_ok(run, run.workflow(["bandage"]), samples="first:1")
    assert run.path("assembly/spades/rnaviral/bandage/S1.png").read_bytes().startswith(
        b"\x89PNG")
    svg = run.read("assembly/spades/rnaviral/bandage/S1.svg")
    assert svg.startswith("<svg>") and "lines=2" in svg, svg
    calls = phase2_calls(log)
    assert len(calls) == 2, calls
    for call in calls:
        assert call["args"][0] == "image", call
        assert call["args"][-2:] == ["--height", "1000"], call
        assert os.path.realpath(os.path.dirname(call["args"][2])).startswith(
            os.path.realpath(run.path("tmp"))), call
        assert os.path.realpath(call["cwd"]) == os.path.realpath(
            os.path.dirname(call["args"][2])), call
    phase2_scratch_clean(run)
    print("PASS engine bandage spades PNG/SVG from scratch")

    run = phase2_run(tmp, "bandage_unicycler")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "Bandage")
    run_ok(run, run.workflow(["bandage_unicycler"]),
           "--arg", "assemblers=unicycler", samples="first:1")
    assert run.exists("assembly/unicycler/bandage/S1.png")
    assert run.exists("assembly/unicycler/bandage/S1.svg")
    assert len(phase2_calls(log)) == 2
    phase2_scratch_clean(run)
    print("PASS engine bandage_unicycler unicycler PNG/SVG")

    for name, rule, extra in (
        ("bandage_wrong_asm", "bandage", ("--arg", "assemblers=unicycler")),
        ("bandage_skip_flag", "bandage", ("--arg", "skip_bandage=true")),
        ("bandage_skip_asm", "bandage", ("--arg", "skip_assembly=true")),
        ("bandage_np", "bandage", ("--arg", "platform=nanopore")),
        ("bandage_uni_wrong_asm", "bandage_unicycler", ()),
        ("bandage_uni_skip_flag", "bandage_unicycler",
         ("--arg", "assemblers=unicycler", "--arg", "skip_bandage=true")),
    ):
        off = phase2_run(tmp, name)
        phase2_assembly_inputs(off)
        off_log = phase2_stub(off, "Bandage")
        run_ok(off, off.workflow([rule]), *extra, samples="first:1")
        assert not off.exists(
            "assembly/spades/rnaviral/bandage/S1.png"), name
        assert not off.exists(
            "assembly/unicycler/bandage/S1.png"), name
        assert not off_log.exists(), name
        print(f"PASS engine {name}: gate skip")

    run = phase2_run(tmp, "quast_assembly")
    phase2_assembly_inputs(run, samples=("S1", "S2"))
    log = phase2_stub(run, "quast.py")
    run_ok(run, run.workflow(["quast_assembly"]), samples="first:2")
    report = run.read("assembly/spades/rnaviral/quast.spades/report.tsv")
    assert report.splitlines()[0] == "Assembly\t# contigs\tTotal length", report
    assert "S1.scaffolds.fa\t1\t10" in report, report
    assert "S2.scaffolds.fa\t1\t10" in report, report
    assert run.read("assembly/spades/rnaviral/quast.spades.tsv") == report
    calls = phase2_calls(log)
    assert len(calls) == 1, calls
    args = calls[0]["args"]
    assert args[0] == "--output-dir", args
    assert args[args.index("-r") + 1] == "reference/genome.fa", args
    assert args[args.index("--features") + 1] == "reference/genome.gff", args
    assert args[args.index("--threads") + 1] == "1", args
    quast_out_arg = args[args.index("--output-dir") + 1]
    assert os.path.realpath(quast_out_arg).startswith(
        os.path.realpath(run.root)), args
    assert os.path.realpath(quast_out_arg) != os.path.realpath(
        run.path("assembly/spades/rnaviral/quast.spades")), args
    phase2_scratch_clean(run)
    print("PASS engine quast_assembly multi-sample glob/report")

    run = phase2_run(tmp, "quast_assembly_unicycler")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "quast.py")
    run_ok(run, run.workflow(["quast_assembly_unicycler"]),
           "--arg", "assemblers=unicycler", samples="first:1")
    report = run.read("assembly/unicycler/quast.unicycler/report.tsv")
    assert "S1.scaffolds.fa\t1\t10" in report, report
    assert run.read("assembly/unicycler/quast.unicycler.tsv") == report
    assert len(phase2_calls(log)) == 1
    phase2_scratch_clean(run)
    print("PASS engine quast_assembly_unicycler report")

    run = phase2_run(tmp, "quast_assembly_minia")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "quast.py")
    run_ok(run, run.workflow(["quast_assembly_minia"]),
           "--arg", "assemblers=minia", samples="first:1")
    report = run.read("assembly/minia/quast.minia/report.tsv")
    assert "S1.contigs.fa\t1\t10" in report, report
    assert run.read("assembly/minia/quast.minia.tsv") == report
    assert len(phase2_calls(log)) == 1
    phase2_scratch_clean(run)
    print("PASS engine quast_assembly_minia report")

    for name, rule, extra in (
        ("quast_skip_quast_flag", "quast_assembly",
         ("--arg", "skip_assembly_quast=true")),
        ("quast_skip_asm", "quast_assembly", ("--arg", "skip_assembly=true")),
        ("quast_np", "quast_assembly", ("--arg", "platform=nanopore")),
        ("quast_wrong_asm", "quast_assembly",
         ("--arg", "assemblers=unicycler")),
        ("quast_uni_skip_quast_flag", "quast_assembly_unicycler",
         ("--arg", "assemblers=unicycler", "--arg",
          "skip_assembly_quast=true")),
        ("quast_uni_wrong_asm", "quast_assembly_unicycler", ()),
        ("quast_minia_skip_quast_flag", "quast_assembly_minia",
         ("--arg", "assemblers=minia", "--arg", "skip_assembly_quast=true")),
        ("quast_minia_wrong_asm", "quast_assembly_minia", ()),
    ):
        off = phase2_run(tmp, name)
        phase2_assembly_inputs(off)
        off_log = phase2_stub(off, "quast.py")
        run_ok(off, off.workflow([rule]), *extra, samples="first:1")
        assert not off_log.exists(), name
        for rel in ("assembly/spades/rnaviral/quast.spades",
                    "assembly/unicycler/quast.unicycler",
                    "assembly/minia/quast.minia"):
            assert not off.exists(rel), (name, rel)
        print(f"PASS engine {name}: gate skip")

    run = phase2_run(tmp, "abacas")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "abacas.pl")
    run_ok(run, run.workflow(["abacas"]), samples="first:1")
    outdir = "assembly/spades/rnaviral/abacas"
    assert run.read(f"{outdir}/S1.abacas.bin") == "c1\t0\t10\nc2\t10\t20\n"
    assert run.exists(f"{outdir}/S1.abacas.nucmer.delta")
    assert run.exists(f"{outdir}/S1.abacas.nucmer.filtered.delta")
    assert run.exists(f"{outdir}/S1.abacas.nucmer.tiling")
    assert run.read(f"{outdir}/S1.abacas.unused.contigs.out") == "unused\t0\n"
    calls = phase2_calls(log)
    assert len(calls) == 1, calls
    args = calls[0]["args"]
    assert args[args.index("-o") + 1] == "S1.abacas", args
    assert "-m" in args and args[args.index("-p") + 1] == "nucmer", args
    assert os.path.realpath(args[args.index("-q") + 1]).startswith(
        os.path.realpath(run.root)), args
    assert os.path.realpath(calls[0]["cwd"]) != os.path.realpath(
        run.path(outdir)), calls[0]
    phase2_scratch_clean(run)
    print("PASS engine abacas sorted bin and nucmer outputs")

    run = phase2_run(tmp, "abacas_unicycler")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "abacas.pl")
    run_ok(run, run.workflow(["abacas_unicycler"]),
           "--arg", "assemblers=unicycler", samples="first:1")
    assert run.read(
        "assembly/unicycler/abacas/S1.abacas.bin") == "c1\t0\t10\nc2\t10\t20\n"
    assert len(phase2_calls(log)) == 1
    phase2_scratch_clean(run)
    print("PASS engine abacas_unicycler abs paths")

    run = phase2_run(tmp, "abacas_minia")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "abacas.pl")
    run_ok(run, run.workflow(["abacas_minia"]),
           "--arg", "assemblers=minia", samples="first:1")
    assert run.read(
        "assembly/minia/abacas/S1.abacas.bin") == "c1\t0\t10\nc2\t10\t20\n"
    assert len(phase2_calls(log)) == 1
    phase2_scratch_clean(run)
    print("PASS engine abacas_minia uncompressed contigs")

    for name, rule, extra in (
        ("abacas_skip_flag", "abacas", ("--arg", "skip_abacas=true")),
        ("abacas_skip_asm", "abacas", ("--arg", "skip_assembly=true")),
        ("abacas_np", "abacas", ("--arg", "platform=nanopore")),
        ("abacas_wrong_asm", "abacas", ("--arg", "assemblers=unicycler")),
        ("abacas_uni_skip_flag", "abacas_unicycler",
         ("--arg", "assemblers=unicycler", "--arg", "skip_abacas=true")),
        ("abacas_uni_wrong_asm", "abacas_unicycler", ()),
        ("abacas_minia_skip_flag", "abacas_minia",
         ("--arg", "assemblers=minia", "--arg", "skip_abacas=true")),
        ("abacas_minia_wrong_asm", "abacas_minia", ()),
    ):
        off = phase2_run(tmp, name)
        phase2_assembly_inputs(off)
        off_log = phase2_stub(off, "abacas.pl")
        run_ok(off, off.workflow([rule]), *extra, samples="first:1")
        assert not off_log.exists(), name
        for rel in ("assembly/spades/rnaviral/abacas",
                    "assembly/unicycler/abacas",
                    "assembly/minia/abacas"):
            assert not off.exists(rel), (name, rel)
        print(f"PASS engine {name}: gate skip")

    all_assembly = [
        "bandage", "bandage_unicycler",
        "quast_assembly", "quast_assembly_unicycler", "quast_assembly_minia",
        "abacas", "abacas_unicycler", "abacas_minia",
    ]
    run = phase2_run(tmp, "assembly_combo_two")
    phase2_assembly_inputs(run)
    log = phase2_stub(run, "Bandage", "quast.py", "abacas.pl")
    run_ok(run, run.workflow(all_assembly),
           "--arg", "assemblers=spades,unicycler", samples="first:1")
    for rel in (
        "assembly/spades/rnaviral/bandage/S1.png",
        "assembly/spades/rnaviral/bandage/S1.svg",
        "assembly/unicycler/bandage/S1.png",
        "assembly/unicycler/bandage/S1.svg",
        "assembly/spades/rnaviral/quast.spades/report.tsv",
        "assembly/spades/rnaviral/quast.spades.tsv",
        "assembly/unicycler/quast.unicycler/report.tsv",
        "assembly/unicycler/quast.unicycler.tsv",
        "assembly/spades/rnaviral/abacas/S1.abacas.bin",
        "assembly/unicycler/abacas/S1.abacas.bin",
    ):
        assert run.exists(rel), rel
    assert not run.exists("assembly/minia/quast.minia"), "minia should skip"
    assert not run.exists("assembly/minia/abacas"), "minia abacas should skip"
    phase2_scratch_clean(run)
    print("PASS engine assembly combo spades,unicycler")

    run = phase2_run(tmp, "assembly_combo_three")
    phase2_assembly_inputs(run)
    phase2_stub(run, "Bandage", "quast.py", "abacas.pl")
    run_ok(run, run.workflow(all_assembly),
           "--arg", "assemblers=spades,unicycler,minia", samples="first:1")
    for rel in (
        "assembly/minia/quast.minia/report.tsv",
        "assembly/minia/quast.minia.tsv",
        "assembly/minia/abacas/S1.abacas.bin",
    ):
        assert run.exists(rel), rel
    phase2_scratch_clean(run)
    print("PASS engine assembly combo spades,unicycler,minia")

    for name, extra, assemblers in (
        ("assembly_skip_all", ("--arg", "skip_assembly=true"),
         "spades,unicycler,minia"),
        ("assembly_skip_bandage", ("--arg", "skip_bandage=true"),
         "spades,unicycler,minia"),
        ("assembly_skip_quast", ("--arg", "skip_assembly_quast=true"),
         "spades,unicycler,minia"),
        ("assembly_skip_abacas", ("--arg", "skip_abacas=true"),
         "spades,unicycler,minia"),
        ("assembly_np_all", ("--arg", "platform=nanopore"),
         "spades,unicycler,minia"),
    ):
        off = phase2_run(tmp, name)
        phase2_assembly_inputs(off)
        off_log = phase2_stub(off, "Bandage", "quast.py", "abacas.pl")
        rules = all_assembly if name == "assembly_skip_all" or \
            name == "assembly_np_all" else None
        if name == "assembly_skip_bandage":
            rules = ["bandage", "bandage_unicycler"]
        elif name == "assembly_skip_quast":
            rules = ["quast_assembly", "quast_assembly_unicycler",
                     "quast_assembly_minia"]
        elif name == "assembly_skip_abacas":
            rules = ["abacas", "abacas_unicycler", "abacas_minia"]
        run_ok(off, off.workflow(rules),
               "--arg", f"assemblers={assemblers}", *extra, samples="first:1")
        assert not off_log.exists(), name
        for rel in (
            "assembly/spades/rnaviral/bandage/S1.png",
            "assembly/unicycler/bandage/S1.png",
            "assembly/spades/rnaviral/quast.spades",
            "assembly/unicycler/quast.unicycler",
            "assembly/minia/quast.minia",
            "assembly/spades/rnaviral/abacas",
            "assembly/unicycler/abacas",
            "assembly/minia/abacas",
        ):
            assert not off.exists(rel), (name, rel)
        print(f"PASS engine {name}: assembly gate skips")


def scenario_plot_base_density_gates(tmp):
    tmp = Path(tmp) / "phase2_plot"

    def make_run(name, fasta_seq="AACCGGTTAACCCCGGGGNN",
                 mapped=5000, records=10, reads=None):
        run = phase2_run(tmp, name)
        run.write("variants/ivar/consensus/bcftools/S1.consensus.fa",
                  f">S1\n{fasta_seq}\n")
        if mapped is not None:
            run.write("variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat",
                      f"{mapped} + 0 mapped (100.00% : N/A)\n")
        if records is not None:
            run.write("variants/ivar/S1.bcftools_stats.txt",
                      f"SN\t0\tnumber of records:\t{records}\n")
        if reads is not None:
            fastq_gz(run.path("fastq/S1.fastq.gz"), reads)
        log = phase2_stub(run, "Rscript")
        return run, log

    run, log = make_run("illumina_enabled")
    run_ok(run, run.workflow(["plot_base_density"]), samples="first:1")
    base_tsv = (
        "base\tfreq\tperc\nA\t4\t20\nC\t6\t30\nT\t2\t10\nG\t6\t30\n"
        "N\t2\t10\n")
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv"
    ) == base_tsv
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.N_run.tsv"
    ) == "start\twidth\n19\t2\n"
    for name in ("S1.consensus.base_counts.pdf",
                 "S1.consensus.ACTG_density.pdf"):
        p = run.path(
            f"variants/ivar/consensus/bcftools/base_qc/{name}")
        assert p.read_text().startswith("%PDF-1.4"), name
    calls = phase2_calls(log)
    assert len(calls) == 1, calls
    args = calls[0]["args"]
    assert args[args.index("--fasta_files") + 1] == (
        "variants/ivar/consensus/bcftools/S1.consensus.fa"), args
    assert args[args.index("--prefixes") + 1] == "S1.consensus", args
    outdir = args[args.index("--output_dir") + 1]
    assert os.path.realpath(outdir).startswith(
        os.path.realpath(run.path("tmp"))), outdir
    assert os.path.realpath(outdir) != os.path.realpath(
        run.path("variants/ivar/consensus/bcftools/base_qc")), outdir
    phase2_scratch_clean(run)
    print("PASS engine plot_base_density exact base counts and N runs")

    run, log = make_run("illumina_no_n", fasta_seq="ACGTACGT")
    run_ok(run, run.workflow(["plot_base_density"]), samples="first:1")
    no_n_tsv = run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv")
    assert "N\t" not in no_n_tsv and "A\t2\t25" in no_n_tsv, no_n_tsv
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.N_run.tsv"
    ) == "start\twidth\n"
    print("PASS engine plot_base_density accepts zero-N header-only table")

    for name, extra, kwargs in (
        ("skip_consensus", ("--arg", "skip_consensus=true"), {}),
        ("skip_consensus_plots", ("--arg", "skip_consensus_plots=true"), {}),
        ("mapped_equal_threshold", (),
         {"mapped": 1000, "records": 10}),
        ("variant_records_zero", (),
         {"mapped": 5000, "records": 0}),
    ):
        off, off_log = make_run(name, **kwargs)
        run_ok(off, off.workflow(["plot_base_density"]), *extra,
               samples="first:1")
        assert not off.exists(
            "variants/ivar/consensus/bcftools/base_qc"), name
        assert not off_log.exists(), name
        print(f"PASS engine plot_base_density gate skip: {name}")

    run, log = make_run("nanopore_enabled", mapped=None, records=None,
                        reads=20)
    run_ok(run, run.workflow(["plot_base_density"]),
           "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=10",
           samples="first:1")
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv"
    ) == base_tsv
    assert len(phase2_calls(log)) == 1
    phase2_scratch_clean(run)
    print("PASS engine plot_base_density nanopore reads gate enabled")

    off, off_log = make_run("nanopore_equal_reads", mapped=None, records=None,
                            reads=10)
    run_ok(off, off.workflow(["plot_base_density"]),
           "--arg", "platform=nanopore", "--arg", "min_guppyplex_reads=10",
           samples="first:1")
    assert not off.exists("variants/ivar/consensus/bcftools/base_qc")
    assert not off_log.exists()
    print("PASS engine plot_base_density nanopore strict reads threshold skip")


GATED_BCFTOOLS_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bcftools", "args": args, "cwd": os.getcwd()}) + "\n")
if not args:
    sys.exit(2)
sub = args[0]
if os.environ.get("STUB_BCFTOOLS_FAIL_SUB") == sub:
    sys.exit(1)
if sub == "filter":
    p = args[args.index("--output") + 1]
    with gzip.open(p, "wt") as fh:
        fh.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t241\t.\tC\tT\t.\tPASS\t.\n")
    sys.exit(0)
if sub == "view" and "-h" in args:
    p = args[-1]
    with gzip.open(p, "rt") as fh:
        fh.readline()
    print("##fileformat=VCFv4.2")
    print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    sys.exit(0)
if sub == "consensus":
    sys.stdin.read()
    print(">chr1")
    print("ACGTACGTAC")
    sys.exit(0)
if sub == "stats":
    p = args[-1]
    if not os.path.isfile(p):
        sys.exit(4)
    gzip.open(p, "rb").read()
    print("# This file was produced by bcftools stats")
    print("SN\t0\tnumber of records:\t1")
    sys.exit(0)
sys.exit(2)
"""

GATED_SAMTOOLS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "samtools", "args": args, "cwd": os.getcwd()}) + "\n")
if not args:
    sys.exit(2)
if args[0] == "mpileup":
    print("chr1\t5\t.\t3\t0\t3\t0\t0\t0\t0")
    sys.exit(0)
sys.exit(2)
"""

GATED_BEDTOOLS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bedtools", "args": args, "cwd": os.getcwd()}) + "\n")
if not args:
    sys.exit(2)
if args[0] == "merge":
    src = args[args.index("-i") + 1]
    sys.stdout.write(open(src).read())
elif args[0] == "maskfasta":
    fi = args[args.index("-fi") + 1]
    fo = args[args.index("-fo") + 1]
    with open(fo, "w") as out, open(fi) as inp:
        out.write(inp.read())
else:
    sys.exit(2)
"""

GATED_IVAR_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "ivar", "args": args, "cwd": os.getcwd()}) + "\n")
if not args or args[0] != "consensus":
    sys.exit(2)
prefix = args[args.index("-p") + 1]
sys.stdin.read()
open(prefix + ".fa", "w").write(">chr1\nACGTACGTAC\n")
"""


def gated_fixture(root, *, mapped=5000, records=1, reads=20,
                  precreate_filtered=True, precreate_consensus=True,
                  precreate_snpeff=False):
    from test_rule_branch_coverage_phase3 import (
        SNPEFF_ANN_STUB as GATED_SNPEFF_STUB,
        SNPSIFT_STUB as GATED_SNPSIFT_STUB,
        BGZIP_STUB as GATED_BGZIP_STUB,
        TABIX_STUB as GATED_TABIX_STUB,
        PANGOLIN_STUB as GATED_PANGOLIN_STUB,
        NEXTCLADE_STUB as GATED_NEXTCLADE_STUB,
    )
    run = MinimalRun(root)
    run.path("tmp").mkdir(exist_ok=True)
    run.env["TMPDIR"] = str(run.path("tmp"))
    log = run.root / "stub.log"
    run.env["STUB_ARGS_LOG"] = str(log)
    stubs = {
        "bcftools": GATED_BCFTOOLS_STUB,
        "samtools": GATED_SAMTOOLS_STUB,
        "bedtools": GATED_BEDTOOLS_STUB,
        "ivar": GATED_IVAR_STUB,
        "snpEff": GATED_SNPEFF_STUB,
        "SnpSift": GATED_SNPSIFT_STUB,
        "bgzip": GATED_BGZIP_STUB,
        "tabix": GATED_TABIX_STUB,
        "pangolin": GATED_PANGOLIN_STUB,
        "nextclade": GATED_NEXTCLADE_STUB,
        "Rscript": RSCRIPT_BASE_DENSITY_STUB,
    }
    for name, body in stubs.items():
        run.write_stub(name, body, python=True)
    run.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
    run.write("reference/snpeff_db/genes.gff", "##gff\n")
    run.write("reference/snpeff.config", "genome : stub\n")
    run.write("reference/nextclade_db/versions.json", "{}\n")
    run.write("test/fixtures/refs/pangolin_db/pangolin_data.csv",
              "lineage\nB.1\n")
    run.write("reference/pangolin_db/pangolin_data.csv", "lineage\nB.1\n")
    run.write("variants/bowtie2/S1.ivar_trim.sorted.bam", "BAM\n")
    run.write("variants/bowtie2/S1.sorted.bam", "BAM\n")
    run.write("variants/bowtie2/S1.analysis.sorted.bam", "BAM\n")
    write_gz(
        run.path("variants/ivar/S1.sorted.vcf.gz"),
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t241\t.\tC\tT\t.\tPASS\t.\n")
    if precreate_filtered:
        write_gz(
            run.path("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz"),
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t10\t.\tA\tT\t.\tPASS\t.\n")
    if precreate_consensus:
        run.write("variants/ivar/consensus/bcftools/S1.consensus.fa",
                  ">S1\nAACCGGTTAACCCCGGGGNN\n")
    if precreate_snpeff:
        write_gz(
            run.path("variants/ivar/snpeff/S1.snpeff.vcf.gz"),
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t241\t.\tC\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|S\n")
    if mapped is not None:
        run.write("variants/bowtie2/samtools_stats/S1.sorted.bam.flagstat",
                  f"{mapped} + 0 mapped (100.00% : N/A)\n")
    if records is not None:
        run.write("variants/ivar/S1.bcftools_stats.txt",
                  f"SN\t0\tnumber of records:\t{records}\n")
    if reads is not None:
        fastq_gz(run.path("fastq/S1.fastq.gz"), reads)
    return run, log


def gated_calls(log):
    if not log.exists():
        return []
    return [json.loads(line) for line in log.read_text().splitlines()]


def scenario_gated_variant_consensus_family(tmp):
    tmp = Path(tmp) / "gated_family"
    base_tsv = (
        "base\tfreq\tperc\nA\t4\t20\nC\t6\t30\nT\t2\t10\nG\t6\t30\n"
        "N\t2\t10\n")

    # Illumina enabled branch: mapped > min_mapped_reads and
    # bcftools_stats variant records > 0 enable the whole filtered family.
    run, log = gated_fixture(tmp / "illumina_enabled")
    wf = run.workflow(["consensus_filter", "snpeff_ann", "pangolin",
                       "nextclade", "plot_base_density"])
    run_ok(run, wf, samples="first:1", jobs="2")
    with gzip.open(
            run.path("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz"),
            "rt") as fh:
        filtered = fh.read()
    assert "##fileformat=VCFv4.2" in filtered, filtered
    assert "chr1\t241" in filtered, filtered
    assert run.exists(
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz.tbi")
    with gzip.open(
            run.path("variants/ivar/snpeff/S1.snpeff.vcf.gz"), "rt") as fh:
        snpeff_vcf = fh.read()
    assert "chr1\t241" in snpeff_vcf and "ANN=" in snpeff_vcf, snpeff_vcf
    assert run.exists("variants/ivar/snpeff/S1.snpeff.vcf.gz.tbi")
    assert "missense_variant (1)" in run.read(
        "variants/ivar/snpeff/S1.snpeff.csv")
    summary = run.read("variants/ivar/snpeff/S1.snpeff.summary.html")
    assert "SnpEff: Variant analysis" in summary and "<table" in summary
    assert "SN\t0\tnumber of records:\t1" in run.read(
        "variants/ivar/snpeff/bcftools_stats/S1.snpeff.bcftools_stats.txt")
    assert run.read(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
    ) == "taxon,lineage,conflict,notes\nS1,B.1.617.2,0.99,stub\n"
    assert run.read(
        "variants/ivar/consensus/bcftools/nextclade/S1.csv"
    ) == "seqName;clade;qc.overallScore\nS1;20I;0.99\n"
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv"
    ) == base_tsv
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.N_run.tsv"
    ) == "start\twidth\n19\t2\n"
    for name in ("S1.consensus.base_counts.pdf",
                 "S1.consensus.ACTG_density.pdf"):
        assert run.read(
            f"variants/ivar/consensus/bcftools/base_qc/{name}"
        ).startswith("%PDF-1.4")
    calls = gated_calls(log)
    by_tool = {}
    for call in calls:
        tool = call.get("tool")
        if tool is None and "--fasta_files" in call.get("args", []):
            tool = "Rscript"
        by_tool.setdefault(tool, []).append(call)
    for tool in ("bcftools", "snpEff", "bgzip", "tabix", "pangolin",
                 "nextclade", "Rscript"):
        assert tool in by_tool, (tool, sorted(by_tool))
    filt = [c for c in by_tool["bcftools"] if c["args"][:1] == ["filter"]]
    assert len(filt) == 1, by_tool["bcftools"]
    args = filt[0]["args"]
    assert args[args.index("--include") + 1] == "FORMAT/ALT_FREQ >= 0.75", args
    xdg = by_tool["pangolin"][0]["XDG_CACHE_HOME"]
    assert os.path.realpath(xdg).startswith(
        os.path.realpath(run.path("tmp"))), xdg
    assert not run.exists("snpEff_summary.html")
    phase2_scratch_clean(run)
    print("PASS engine illumina zero-variant family enabled branch")

    # bcftools caller branch uses the AD/DP include expression.
    run, log = gated_fixture(tmp / "filter_bcftools")
    run_ok(run, run.workflow(["consensus_filter_bcftools"]),
           "--arg", "variant_caller=bcftools", samples="first:1")
    with gzip.open(
            run.path("variants/ivar/consensus/bcftools/S1.filtered.vcf.gz"),
            "rt") as fh:
        assert "chr1\t241" in fh.read()
    assert run.exists(
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz.tbi")
    filt = [c for c in gated_calls(log)
            if c["tool"] == "bcftools" and c["args"][:1] == ["filter"]]
    assert filt and filt[0]["args"][filt[0]["args"].index("--include") + 1] == (
        "FORMAT/AD[:1] / FORMAT/DP >= 0.75"), filt
    phase2_scratch_clean(run)
    print("PASS engine consensus_filter_bcftools bcftools caller branch")

    # consensus_call / consensus_call_wgs (bcftools consensus caller).
    for name, extra in (
        ("consensus_call", []),
        ("consensus_call_wgs", ["--arg", "protocol=metagenomic"]),
    ):
        run, log = gated_fixture(tmp / name)
        run_ok(run, run.workflow([name]), *extra, samples="first:1")
        assert run.read(
            "variants/ivar/consensus/bcftools/S1.consensus.fa"
        ) == ">S1 chr1\nACGTACGTAC\n"
        assert not run.exists("S1.lowcov_positions.txt")
        assert not run.exists("S1.masked.fa")
        phase2_scratch_clean(run)
        print(f"PASS engine {name} consensus FASTA and scratch")

    # consensus_ivar / consensus_ivar_wgs (ivar consensus caller).
    for name, extra in (
        ("consensus_ivar", ["--arg", "consensus_caller=ivar"]),
        ("consensus_ivar_wgs",
         ["--arg", "consensus_caller=ivar", "--arg", "protocol=metagenomic"]),
    ):
        run, log = gated_fixture(tmp / name)
        run_ok(run, run.workflow([name]), *extra, samples="first:1")
        assert run.read(
            "variants/ivar/consensus/bcftools/S1.consensus.fa"
        ) == ">chr1\nACGTACGTAC\n"
        phase2_scratch_clean(run)
        print(f"PASS engine {name} ivar consensus FASTA and scratch")

    # snpsift_extract is a separate run because its input is snpeff_ann's
    # output path.
    run, log = gated_fixture(tmp / "snpsift_extract",
                             precreate_snpeff=True)
    run_ok(run, run.workflow(["snpsift_extract"]), samples="first:1")
    assert run.read("variants/ivar/snpeff/S1.snpsift.txt") == (
        "CHROM\tPOS\tREF\tALT\tANN[*].GENE\tANN[*].GENEID\tANN[*].IMPACT\n"
        "chr1\t241\tC\tT\tS\tgene-S\tMODERATE\n")
    phase2_scratch_clean(run)
    print("PASS engine snpsift_extract annotation table and scratch")

    # pangolin_run_updated branch (pango_database empty -> reference DB).
    run, log = gated_fixture(tmp / "pangolin_run_updated")
    run_ok(run, run.workflow(["pangolin_run_updated"]),
           "--arg", "pango_database=", samples="first:1")
    assert run.read(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
    ) == "taxon,lineage,conflict,notes\nS1,B.1.617.2,0.99,stub\n"
    pcalls = [c for c in gated_calls(log) if c["tool"] == "pangolin"]
    assert pcalls and pcalls[0]["args"][1:3] == [
        "--datadir", "reference/pangolin_db"], pcalls
    phase2_scratch_clean(run)
    print("PASS engine pangolin_run_updated updated-data branch")

    # Zero-variant branch: all five gated-off rules skip, no tool invoked,
    # and no declared output is produced.
    run, log = gated_fixture(tmp / "zero_variant_skip", records=0)
    wf = run.workflow(["snpeff_ann", "snpsift_extract", "pangolin",
                       "nextclade", "plot_base_density"])
    run_ok(run, wf, samples="first:1")
    for out in (
        "variants/ivar/snpeff/S1.snpeff.vcf.gz",
        "variants/ivar/snpeff/S1.snpsift.txt",
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv",
        "variants/ivar/consensus/bcftools/nextclade/S1.csv",
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv",
    ):
        assert not run.exists(out), out
    assert not log.exists(), gated_calls(log)
    print("PASS engine illumina zero-variant skip branch")

    # consensus_caller=ivar: upstream runs CONSENSUS_IVAR on all mapped
    # samples and passes every consensus to Pangolin/Nextclade/base-density,
    # including when bcftools stats report zero variant records. The bcftools
    # SN>0 gate must not apply to the ivar consensus path.
    run, log = gated_fixture(tmp / "ivar_consensus_zero_variant",
                             records=0, precreate_consensus=False)
    run_ok(run, run.workflow(["consensus_ivar"]),
           "--arg", "consensus_caller=ivar", samples="first:1")
    assert run.exists(
        "variants/ivar/consensus/bcftools/S1.consensus.fa")
    assert "SN\t0\tnumber of records:\t0" in run.read(
        "variants/ivar/S1.bcftools_stats.txt")
    phase2_scratch_clean(run)
    run, log = gated_fixture(tmp / "ivar_consensus_zero_downstream",
                             records=0, precreate_consensus=True)
    wf = run.workflow(["pangolin", "nextclade", "plot_base_density"])
    run_ok(run, wf, "--arg", "consensus_caller=ivar", samples="first:1", jobs="2")
    assert run.exists(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    assert run.exists("variants/ivar/consensus/bcftools/nextclade/S1.csv")
    assert run.exists(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv")
    calls = gated_calls(log)
    for tool in ("pangolin", "nextclade"):
        assert any(c.get("tool") == tool for c in calls), (tool, calls)
    assert any(c.get("tool") is None and "--fasta_files" in c.get("args", [])
               for c in calls), calls
    phase2_scratch_clean(run)
    print("PASS engine consensus_caller=ivar zero-variant routing")

    # Mutation self-test: removing the ivar-caller bypass clause from
    # pangolin's when gate must make the same zero-variant fixture skip.
    run, log = gated_fixture(tmp / "ivar_consensus_gate_mutation",
                             records=0, precreate_consensus=True)
    wf = run.workflow(["pangolin"])
    text = wf.read_text()
    needles = [
        "config.consensus_caller == 'ivar' || ",
    ]
    mutated = text
    for needle in needles:
        assert needle in mutated, text
        mutated = mutated.replace(needle, "", 1)
    mut_wf = run.path("mutated_ivar_gate.oxoflow")
    mut_wf.write_text(mutated)
    run_ok(run, mut_wf, "--arg", "consensus_caller=ivar", samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    assert not log.exists()
    print("PASS engine consensus_caller=ivar gate-removal mutation detected")

    # Mutation self-test: remove the runtime variant-records atom from
    # snpeff_ann's when expression; the same zero-variant fixture must then
    # run snpeff_ann, proving the skip assertions detect gate removal.
    run, log = gated_fixture(tmp / "zero_variant_gate_mutation", records=0)
    wf = run.workflow(["snpeff_ann"])
    text = wf.read_text()
    marker = " && regex_extract('variants/ivar/{sample}.bcftools_stats.txt'"
    start = text.find(marker)
    assert start != -1, text
    close = text.find('"', start)
    assert close != -1, text
    mutated = text[:start] + text[close:]
    assert mutated != text
    mut_wf = run.path("mutated_variant_gate.oxoflow")
    mut_wf.write_text(mutated)
    run_ok(run, mut_wf, samples="first:1")
    assert run.exists("variants/ivar/snpeff/S1.snpeff.vcf.gz")
    assert log.exists() and gated_calls(log), "mutated snpeff_ann did not run"
    print("PASS engine runtime variant-record gate-removal mutation detected")

    run, log = gated_fixture(tmp / "consensus_filter_zero_skip", records=0,
                             precreate_filtered=False)
    run_ok(run, run.workflow(["consensus_filter"]), samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz")
    assert not log.exists()
    print("PASS engine consensus_filter zero-variant skip branch")

    run, log = gated_fixture(tmp / "consensus_call_zero_skip", records=0,
                             precreate_consensus=False)
    run_ok(run, run.workflow(["consensus_call"]), samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/S1.consensus.fa")
    assert not log.exists()
    print("PASS engine consensus_call zero-variant skip branch")

    run, log = gated_fixture(tmp / "consensus_filter_bcftools_zero_skip",
                             records=0, precreate_filtered=False)
    run_ok(run, run.workflow(["consensus_filter_bcftools"]),
           "--arg", "variant_caller=bcftools", samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/S1.filtered.vcf.gz")
    assert not log.exists()
    print("PASS engine consensus_filter_bcftools zero-variant skip branch")

    run, log = gated_fixture(tmp / "consensus_call_wgs_zero_skip", records=0,
                             precreate_consensus=False)
    run_ok(run, run.workflow(["consensus_call_wgs"]),
           "--arg", "protocol=metagenomic", samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/S1.consensus.fa")
    assert not log.exists()
    print("PASS engine consensus_call_wgs zero-variant skip branch")

    run, log = gated_fixture(tmp / "pangolin_run_updated_zero_skip",
                             records=0)
    run_ok(run, run.workflow(["pangolin_run_updated"]),
           "--arg", "pango_database=", samples="first:1")
    assert not run.exists(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    assert not log.exists()
    print("PASS engine pangolin_run_updated zero-variant skip branch")

    # Strict mapped threshold: mapped == min_mapped_reads skips.
    run, log = gated_fixture(tmp / "mapped_equal_skip", mapped=1000,
                             records=1)
    wf = run.workflow(["snpeff_ann", "snpsift_extract", "pangolin",
                       "nextclade", "plot_base_density"])
    run_ok(run, wf, samples="first:1")
    assert not run.exists("variants/ivar/snpeff/S1.snpeff.vcf.gz")
    assert not run.exists("variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    assert not log.exists()
    print("PASS engine illumina mapped threshold equality skip branch")

    # Nanopore branch: reads_count > min_guppyplex_reads opens the OR gate
    # without variant stats or mapped flagstat.
    run, log = gated_fixture(tmp / "nanopore_enabled", mapped=None,
                             records=None, reads=20)
    wf = run.workflow(["snpeff_ann", "pangolin", "nextclade",
                       "plot_base_density"])
    run_ok(run, wf, "--arg", "platform=nanopore",
           "--arg", "min_guppyplex_reads=10", samples="first:1")
    assert run.exists("variants/ivar/snpeff/S1.snpeff.vcf.gz")
    assert run.exists(
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv")
    assert run.exists(
        "variants/ivar/consensus/bcftools/nextclade/S1.csv")
    assert run.read(
        "variants/ivar/consensus/bcftools/base_qc/S1.consensus.base_counts.tsv"
    ) == base_tsv
    phase2_scratch_clean(run)
    print("PASS engine nanopore reads-gate enabled family")

    run, log = gated_fixture(tmp / "nanopore_snpsift", mapped=None,
                             records=None, reads=20, precreate_snpeff=True)
    run_ok(run, run.workflow(["snpsift_extract"]),
           "--arg", "platform=nanopore",
           "--arg", "min_guppyplex_reads=10", samples="first:1")
    assert run.read("variants/ivar/snpeff/S1.snpsift.txt").startswith(
        "CHROM\tPOS\tREF\tALT")
    phase2_scratch_clean(run)
    print("PASS engine nanopore snpsift_extract enabled branch")

    run, log = gated_fixture(tmp / "nanopore_equal_skip", mapped=None,
                             records=None, reads=10)
    wf = run.workflow(["snpeff_ann", "pangolin", "nextclade",
                       "plot_base_density"])
    run_ok(run, wf, "--arg", "platform=nanopore",
           "--arg", "min_guppyplex_reads=10", samples="first:1")
    for out in (
        "variants/ivar/snpeff/S1.snpeff.vcf.gz",
        "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv",
        "variants/ivar/consensus/bcftools/nextclade/S1.csv",
        "variants/ivar/consensus/bcftools/base_qc",
    ):
        assert not run.exists(out), out
    assert not log.exists()
    print("PASS engine nanopore strict reads threshold skip branch")


KRAKEN2_READS_GATE_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
def opt(name):
    return args[args.index(name) + 1]
open(opt("--report"), "w").write(
    "100\t100\t0\tU\t0\tunclassified\n")
for dest in (opt("--unclassified-out"), opt("--classified-out")):
    for i in (1, 2):
        with open(dest.replace("#", f"_{i}"), "w") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")
"""

PIGZ_READS_GATE_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
if "-t" in args:
    with gzip.open(args[-1], "rb") as fh:
        fh.read()
    sys.exit(0)
files = []
skip = False
for a in args:
    if skip:
        skip = False
        continue
    if a in ("-p",):
        skip = True
        continue
    if a.startswith("-"):
        continue
    files.append(a)
for p in files:
    data = open(p, "rb").read()
    open(p + ".gz", "wb").write(gzip.compress(data))
    os.unlink(p)
"""


def _bowtie2_index(run):
    for suffix in ("1.bt2", "2.bt2", "3.bt2", "4.bt2",
                   "rev.1.bt2", "rev.2.bt2"):
        run.write(f"reference/bowtie2/genome.fa.{suffix}", "idx")


def scenario_fastp_empty_reads_gate(tmp):
    """Production reads_count('fastp/...') > 0 gates, both branches.

    Zero-record (valid gzip) fastp outputs must skip kraken2, align_bowtie2,
    align_bowtie2_hostfiltered, assembly_fastq and assembly_kraken2_reads;
    non-empty fastp outputs must open each gate and let the real shell run.
    """
    tmp = Path(tmp) / "fastp_reads_gate"

    # False branch: empty gzip fastp outputs, one run per config branch.
    run = MinimalRun(tmp / "empty_default")
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    for tool in ("kraken2", "bowtie2", "samtools", "pigz"):
        run.write_stub(tool, MARKER_STUB, python=True)
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 0)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 0)
    run.write("reference/kraken2_db/hash.k2d", "HASH\n")
    _bowtie2_index(run)
    wf = run.workflow(["kraken2", "align_bowtie2",
                       "assembly_kraken2_reads"])
    proc = run_ok(run, wf, samples="first:1")
    assert "condition evaluated to false" in (proc.stdout + proc.stderr)
    assert list(markers.iterdir()) == [], [p.name for p in markers.iterdir()]
    for rel in ("kraken2/S1.kraken2.report.txt",
                "variants/bowtie2/S1.bam",
                "assembly/reads/S1_1.fastq.gz"):
        assert not run.exists(rel), rel
    print("PASS engine empty fastp outputs skip kraken2/align/assembly reads")

    run = MinimalRun(tmp / "empty_hostfiltered")
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    for tool in ("bowtie2", "samtools"):
        run.write_stub(tool, MARKER_STUB, python=True)
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 0)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 0)
    # Stage the host-filter source inputs unconditionally: the rule is
    # gated on fastp reads_count > 0, but engine v0.36.1 validates missing
    # workflow source inputs before evaluating runtime gates, and this
    # minimal workflow has no kraken2 producer rule.
    fastq_gz(run.path("kraken2/S1.unclassified_1.fastq.gz"), 1)
    fastq_gz(run.path("kraken2/S1.unclassified_2.fastq.gz"), 1)
    _bowtie2_index(run)
    run_ok(run, run.workflow(["align_bowtie2_hostfiltered"]),
           "--arg", "kraken2_variants_host_filter=true", samples="first:1")
    assert list(markers.iterdir()) == [], [p.name for p in markers.iterdir()]
    assert not run.exists("variants/bowtie2/S1.bam")
    print("PASS engine empty fastp outputs skip align_bowtie2_hostfiltered")

    run = MinimalRun(tmp / "empty_assembly_fastq")
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 0)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 0)
    run_ok(run, run.workflow(["assembly_fastq"]),
           "--arg", "kraken2_assembly_host_filter=false", samples="first:1")
    assert not run.exists("assembly/reads/S1_1.fastq.gz")
    print("PASS engine empty fastp outputs skip assembly_fastq")

    # True branch: one-read fastp FASTQs open every gate and shells succeed.
    run = MinimalRun(tmp / "nonempty_kraken2")
    markers = run.root / "markers"
    markers.mkdir()
    run.env["STUB_MARKER_DIR"] = str(markers)
    run.write_stub("kraken2", KRAKEN2_READS_GATE_STUB, python=True)
    run.write_stub("pigz", PIGZ_READS_GATE_STUB, python=True)
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 1)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 1)
    run.write("reference/kraken2_db/hash.k2d", "HASH\n")
    run_ok(run, run.workflow(["kraken2"]), samples="first:1")
    assert run.exists("kraken2/S1.kraken2.report.txt")
    assert run.exists("kraken2/S1.unclassified_1.fastq.gz")
    assert gzip.decompress(
        run.path("kraken2/S1.unclassified_2.fastq.gz").read_bytes()
    ) == b"@r1\nACGT\n+\nIIII\n"
    print("PASS engine nonempty fastp outputs run kraken2 gate branch")

    for name, rule, extra in (
        ("nonempty_align", "align_bowtie2", ()),
        ("nonempty_hostfiltered", "align_bowtie2_hostfiltered",
         ("--arg", "kraken2_variants_host_filter=true")),
    ):
        run = MinimalRun(tmp / name)
        run.write_stub("bowtie2", BOWTIE2_STUB, python=True)
        run.write_stub("samtools", SAMTOOLS_STUB, python=True)
        fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 1)
        fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 1)
        fastq_gz(run.path("kraken2/S1.unclassified_1.fastq.gz"), 1)
        fastq_gz(run.path("kraken2/S1.unclassified_2.fastq.gz"), 1)
        _bowtie2_index(run)
        run_ok(run, run.workflow([rule]), *extra, samples="first:1")
        assert run.exists("variants/bowtie2/S1.bam"), name
        assert run.exists("variants/bowtie2/log/S1.bowtie2.log"), name
    print("PASS engine nonempty fastp outputs run both alignment gates")

    run = MinimalRun(tmp / "nonempty_assembly_fastq")
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 1)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 1)
    run_ok(run, run.workflow(["assembly_fastq"]),
           "--arg", "kraken2_assembly_host_filter=false", samples="first:1")
    assert gzip.decompress(
        run.path("assembly/reads/S1_1.fastq.gz").read_bytes()
    ) == gzip.decompress(run.path("fastp/S1_1.fastp.fastq.gz").read_bytes())
    assert run.exists("assembly/reads/S1_2.fastq.gz")
    print("PASS engine nonempty fastp outputs run assembly_fastq gate branch")

    run = MinimalRun(tmp / "nonempty_assembly_kraken2")
    fastq_gz(run.path("fastp/S1_1.fastp.fastq.gz"), 1)
    fastq_gz(run.path("fastp/S1_2.fastp.fastq.gz"), 1)
    fastq_gz(run.path("kraken2/S1.unclassified_1.fastq.gz"), 1)
    fastq_gz(run.path("kraken2/S1.unclassified_2.fastq.gz"), 1)
    run_ok(run, run.workflow(["assembly_kraken2_reads"]), samples="first:1")
    assert gzip.decompress(
        run.path("assembly/reads/S1_2.fastq.gz").read_bytes()
    ) == b"@r0\nACGTACGT\n+\nIIIIIIII\n"
    print("PASS engine nonempty fastp outputs run assembly_kraken2_reads")


SAMTOOLS_FAIDX_ENGINE_STUB = r"""
import sys
args = sys.argv[1:]
if not args or args[0] != "faidx":
    sys.exit(2)
path = args[1]
records = []
name = None
length = 0
with open(path) as fh:
    for line in fh:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, length))
            name = line[1:].split()[0]
            length = 0
        else:
            length += len(line)
    if name is not None:
        records.append((name, length))
with open(path + ".fai", "w") as fh:
    for name, length in records:
        fh.write(f"{name}\t{length}\t0\t{length}\t{length + 1}\n")
"""

ARTIC_GUPPYPLEX_ENGINE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(args) + "\n")
out = args[args.index("--output") + 1]
os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
open(out, "w").write("@r1\nACGT\n+\nIIII\n")
"""

PIGZ_ENGINE_STUB = r"""
import gzip, os, sys
args = sys.argv[1:]
if "-t" in args:
    with gzip.open(args[-1], "rb") as fh:
        fh.read()
    sys.exit(0)
path = [a for a in args if not a.startswith("-") and not a.isdigit()][-1]
with open(path, "rb") as fh:
    payload = fh.read()
if not path.endswith(".gz"):
    path = path + ".gz"
with open(path, "wb") as fh:
    fh.write(gzip.compress(payload))
"""


def scenario_audit_p1_staging_and_barcode_gate(tmp):
    """P1-1 configured references drive downstream consumers; P2-3 strict
    barcode-read gate before guppyplex."""
    tmp = Path(tmp) / "audit_p1"
    run = MinimalRun(tmp / "custom_refs")
    run.write("custom/alt.fa",
              ">altchr\nACGTACGTACGT\n>alt2\nTTTT\n")
    run.write("custom/alt.gff",
              "##gff-version 3\naltchr\tx\tgene\t1\t4\t.\t+\t.\tID=g1\n")
    run.write("custom/alt.bed", "altchr\t0\t4\tp1\t0\t+\n")
    run.write_stub("samtools", SAMTOOLS_FAIDX_ENGINE_STUB, python=True)
    run.write_stub("bedtools", BEDTOOLS_ENGINE_STUB, python=True)
    wf = run.workflow(["stage_fasta", "stage_gff", "stage_primer_bed",
                       "prepare_genome", "get_primer_fasta"])
    run_ok(run, wf,
           "--arg", "fasta=custom/alt.fa",
           "--arg", "gff=custom/alt.gff",
           "--arg", "primer_bed=custom/alt.bed",
           samples="first:1")
    assert run.read("reference/genome.fa").startswith(">altchr\n")
    assert ">chr1" not in run.read("reference/genome.fa")
    assert run.read("reference/genome.gff").endswith("ID=g1\n")
    assert run.read("reference/primers.bed") == "altchr\t0\t4\tp1\t0\t+\n"
    assert run.read("reference/genome.sizes") == "altchr\t12\nalt2\t4\n"
    assert run.read("reference/primers.fa") == ">p1\nACGT\n"
    print("PASS engine P1-1 configured references staged and consumed downstream")

    def assert_barcode_case(run, log, reads, expect_guppyplex):
        assert run.read("qc/barcode_reads/S1.count.txt") == f"{reads}\n"
        qc = run.path("qc/fail_guppyplex_count_samples_mqc.tsv")
        assert qc.is_file() and qc.stat().st_size > 0, "guppyplex_qc missing output"
        qc_text = qc.read_text()
        if expect_guppyplex:
            assert run.exists("fastq/S1.fastq.gz"), f"{reads}: guppyplex FASTQ missing"
            with gzip.open(run.path("fastq/S1.fastq.gz"), "rt") as fh:
                assert fh.read().startswith("@r1\nACGT")
            assert log.exists() and "guppyplex" in log.read_text(), \
                f"{reads}: artic guppyplex not invoked"
            assert "S1\t1" in qc_text, \
                f"{reads}: guppyplex_qc did not report stub guppyplex count: {qc_text!r}"
        else:
            assert not run.exists("fastq/S1.fastq.gz"), \
                f"{reads}: guppyplex ran below/at threshold"
            assert not log.exists(), \
                f"{reads}: artic invoked below/at threshold: {log.read_text()}"
            assert qc_text == "Sample\tRead count\n", qc_text

    def run_barcode_case(name, reads, jobs, extra_args, expect_guppyplex):
        # Producer and consumer start together on a fresh tree: the engine
        # must order barcode_read_count before artic_guppyplex via the
        # declared depends_on edge (regex_extract does not create one).
        run = MinimalRun(tmp / name)
        log = run.root / "artic.log"
        run.env["STUB_ARGS_LOG"] = str(log)
        run.write_stub("artic", ARTIC_GUPPYPLEX_ENGINE_STUB, python=True)
        run.write_stub("pigz", PIGZ_ENGINE_STUB, python=True)
        fastq_gz(run.path("test/fixtures/raw_nanopore/barcode1/a.fastq.gz"), reads)
        wf = run.workflow(
            ["barcode_read_count", "artic_guppyplex", "guppyplex_qc"],
            strip_depends=False)
        run_ok(run, wf, "--arg", "platform=nanopore", *extra_args,
               samples="first:1", jobs=str(jobs))
        assert_barcode_case(run, log, reads, expect_guppyplex)
        return run, wf, log

    for jobs in (1, 2):
        for reads, expect in ((99, False), (100, False), (101, True)):
            run_barcode_case(f"barcode_gate_j{jobs}_{reads}",
                             reads, jobs,
                             ("--arg", "min_barcode_reads=100"), expect)
    # Default min_barcode_reads=100 threshold: strict > (99/100 skip, 101 run).
    for reads, expect in ((99, False), (100, False), (101, True)):
        run_barcode_case(f"barcode_gate_default_{reads}",
                         reads, 2, (), expect)

    # Mutation: removing the declared depends_on edge must reproduce the
    # clean-tree silent skip and therefore fail assert_barcode_case.
    run = MinimalRun(tmp / "barcode_gate_mutation")
    log = run.root / "artic.log"
    run.env["STUB_ARGS_LOG"] = str(log)
    run.write_stub("artic", ARTIC_GUPPYPLEX_ENGINE_STUB, python=True)
    run.write_stub("pigz", PIGZ_ENGINE_STUB, python=True)
    fastq_gz(run.path("test/fixtures/raw_nanopore/barcode1/a.fastq.gz"), 101)
    wf = run.workflow(
        ["barcode_read_count", "artic_guppyplex", "guppyplex_qc"],
        strip_depends=False, filename="mutated_barcode_gate.oxoflow")
    text = wf.read_text()
    needle = 'depends_on = ["barcode_read_count"]\n'
    assert needle in text, "barcode depends_on mutation anchor missing"
    wf.write_text(text.replace(needle, "", 1))
    run_ok(run, wf, "--arg", "platform=nanopore",
           "--arg", "min_barcode_reads=100", samples="first:1", jobs="2")
    assert run.read("qc/barcode_reads/S1.count.txt") == "101\n"
    assert not run.exists("fastq/S1.fastq.gz")
    assert not log.exists()
    try:
        assert_barcode_case(run, log, 101, True)
    except AssertionError:
        pass
    else:
        raise AssertionError(
            "removing barcode_read_count dependency was not detected")
    print("PASS engine P2-3 clean-tree barcode gate ordering "
          "(99/100 skip, 101 run, jobs 1/2, default threshold, mutation)")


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
                 scenario_plot_all_filtered,
                 scenario_reference_prep_gates,
                 scenario_index_and_mosdepth_wgs_gates,
                 scenario_pangolin_update_and_nextclade_clade,
                 scenario_reference_and_assembly_rules,
                 scenario_plot_base_density_gates,
                 scenario_gated_variant_consensus_family,
                 scenario_fastp_empty_reads_gate,
                 scenario_audit_p1_staging_and_barcode_gate]
    with tempfile.TemporaryDirectory(prefix="vr-engine-tests-") as tmp:
        for fn in scenarios:
            fn(tmp)
    print(f"ALL {len(scenarios)} engine scenario groups passed")


if __name__ == "__main__":
    main()
