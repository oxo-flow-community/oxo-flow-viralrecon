"""Executed shell tests for the phase-3 gated rules.

Phase-3 coverage hardens the remaining when-gated rules and exercises every
one by rendering and running the exact production shell from main.oxoflow
with deterministic boundary stubs: upstream argument/flag contracts, numeric
output assertions, failure injection (nonzero tool, missing/empty/corrupt
outputs, bad inputs), stale/rerun replacement, per-run scratch cleanup,
fail-closed output validation (including legitimate edge/empty outputs) and
mutation self-tests that removing a guard/clear line makes the check fail.
"""

import gzip
import json
import os
import subprocess
from pathlib import Path

from rule_test_base import RuleShellTestBase


# ---------------------------------------------------------------------------
# Boundary stubs
# ---------------------------------------------------------------------------

FASTQC_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "fastqc", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_FASTQC_FAIL") == "1":
    sys.stderr.write("fastqc failed\n")
    sys.exit(3)
VALUE = {"--threads", "--memory", "--outdir"}
opts, pos = {}, []
i = 0
while i < len(args):
    a = args[i]
    if a in VALUE:
        if i + 1 >= len(args):
            sys.exit(4)
        opts[a] = args[i + 1]
        i += 2
    elif a == "--quiet":
        i += 1
    elif a.startswith("-"):
        sys.stderr.write("unrecognized fastqc option: " + a + "\n")
        sys.exit(5)
    else:
        pos.append(a)
        i += 1
outdir = opts.get("--outdir")
if not outdir or not os.path.isdir(outdir) or len(pos) != 2:
    sys.exit(6)
omit = os.environ.get("STUB_FASTQC_OMIT", "")
empty = os.environ.get("STUB_FASTQC_EMPTY", "")
bad_html = os.environ.get("STUB_FASTQC_BAD_HTML", "")
bad_zip = os.environ.get("STUB_FASTQC_BAD_ZIP", "")
for inp in pos:
    if not os.path.isfile(inp):
        sys.exit(7)
    with gzip.open(inp, "rt") as fh:
        n = sum(1 for _ in fh) // 4
    base = os.path.basename(inp)[:-len(".fastq.gz")] + "_fastqc"
    html = os.path.join(outdir, base + ".html")
    zp = os.path.join(outdir, base + ".zip")
    if not (omit and omit in os.path.basename(html)):
        if empty and empty in os.path.basename(html):
            open(html, "w").close()
        elif bad_html and bad_html in os.path.basename(html):
            open(html, "w").write("not html\n")
        else:
            open(html, "w").write(
                f"<!DOCTYPE html><html><body>Total sequences: {n}</body></html>\n")
    if not (omit and omit in os.path.basename(zp)):
        if empty and empty in os.path.basename(zp):
            open(zp, "w").close()
        elif bad_zip and bad_zip in os.path.basename(zp):
            open(zp, "w").write("not a zip\n")
        else:
            open(zp, "wb").write(b"PK\x03\x04" + f"{base} reads={n}\n".encode())
"""


FASTP_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "fastp", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_FASTP_FAIL") == "1":
    sys.stderr.write("fastp boom\n")
    sys.exit(4)
VALUE = {
    "--in1", "--in2", "--out1", "--out2", "--json", "--html",
    "--failed_out", "--unpaired1", "--unpaired2", "--thread",
    "--cut_mean_quality", "--qualified_quality_phred",
    "--unqualified_percent_limit", "--length_required",
}
FLAGS = {"--detect_adapter_for_pe", "--cut_front", "--cut_tail", "--trim_poly_x"}
opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a in VALUE:
        if i + 1 >= len(args):
            sys.exit(2)
        opts[a] = args[i + 1]
        i += 2
    elif a in FLAGS:
        i += 1
    else:
        sys.stderr.write("unexpected fastp argument: " + a + "\n")
        sys.exit(3)
in1 = opts.get("--in1")
if not in1 or not os.path.isfile(in1) or not os.path.isfile(opts.get("--in2", "")):
    sys.exit(5)
with gzip.open(in1, "rt") as fh:
    n = sum(1 for _ in fh) // 4
# Model fastp 1.0.1's lazy gzip writer and paired-end failure routing
# (peprocessor.cpp:533-580): both-fail pairs are not written to failedOut,
# unpaired1, or unpaired2; only single-mate-pass pairs write the failed mate to
# failedOut and the passing mate to unpaired1/2. A clean sample writes no
# failed reads (save_trimmed_fail=true still creates 0-byte fail files); an
# all-filtered sample (all pairs both-fail) writes 0-byte trimmed and
# fail/unpaired files (upstream gates on reads_count > 0). The default models
# one read1-pass/read2-fail pair plus n-1 passing pairs.
clean = os.environ.get("STUB_FASTP_CLEAN") == "1"
all_filtered = os.environ.get("STUB_FASTP_ALL_FILTERED") == "1"
if all_filtered:
    out_n, fail_n = 0, n
    failed_out_n = unpaired1_n = unpaired2_n = 0
elif clean:
    out_n, fail_n = n, 0
    failed_out_n = unpaired1_n = unpaired2_n = 0
else:
    out_n, fail_n = max(n - 1, 0), 1
    # One single-mate-pass pair: read1 passes, read2 fails.
    failed_out_n = 1 if n > 0 else 0
    unpaired1_n = 1 if n > 0 else 0
    unpaired2_n = 0
omit = os.environ.get("STUB_FASTP_OMIT", "")
empty = os.environ.get("STUB_FASTP_EMPTY", "")
corrupt = os.environ.get("STUB_FASTP_CORRUPT", "")

def skip(path, kind):
    base = os.path.basename(path)
    if omit and omit in base:
        return True
    if kind == "empty" and empty and empty in base:
        open(path, "w").close()
        return True
    if kind == "corrupt" and corrupt and corrupt in base:
        open(path, "w").write("not-gzip\n")
        return True
    return False

def fastq_text(count):
    return "".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(count))

def emit_gz(path, count):
    if skip(path, "corrupt"):
        return
    if skip(path, "empty"):
        return
    if count == 0:
        if os.environ.get("STUB_FASTP_EMPTY_GZIP") == "1":
            with gzip.open(path, "wt") as fh:
                fh.write("")
        else:
            open(path, "wb").close()
        return
    with gzip.open(path, "wt") as fh:
        fh.write(fastq_text(count))

for key, count in (("--out1", out_n), ("--out2", out_n)):
    p = opts.get(key)
    if not p:
        sys.exit(6)
    emit_gz(p, count)
jsonp = opts.get("--json", "")
htmlp = opts.get("--html", "")
if not jsonp or not htmlp:
    sys.exit(7)
if not skip(jsonp, "empty") and not skip(jsonp, "corrupt"):
    open(jsonp, "w").write(json.dumps({
        "summary": {"before_filtering": {"total_reads": n * 2},
                    "after_filtering": {"total_reads": out_n * 2}},
        "filtering_result": {"passed_filter_reads": out_n * 2,
                             "failed_reads": fail_n * 2},
    }))
if not skip(htmlp, "empty") and not skip(htmlp, "corrupt"):
    open(htmlp, "w").write(
        f"<!DOCTYPE html><html><body>fastp processed {n} reads</body></html>\n")
if opts.get("--failed_out"):
    for key, count in (("--failed_out", failed_out_n),
                       ("--unpaired1", unpaired1_n),
                       ("--unpaired2", unpaired2_n)):
        emit_gz(opts[key], count)
if os.environ.get("STUB_FASTP_EMPTY_LOG") != "1":
    sys.stderr.write(f"fastp: processed {n} reads\n")
"""


KRAKEN2_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "kraken2", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_KRAKEN2_FAIL") == "1":
    sys.exit(5)
opts, flags, pos = {}, [], []
i = 0
VALUE = {"--db", "--threads", "--report", "--unclassified-out", "--classified-out"}
while i < len(args):
    a = args[i]
    if a in VALUE:
        opts[a] = args[i + 1]
        i += 2
    elif a in ("--gzip-compressed", "--paired", "--report-zero-counts"):
        flags.append(a)
        i += 1
    elif a == "--output":
        opts[a] = args[i + 1]
        i += 2
    else:
        pos.append(a)
        i += 1
db = opts.get("--db", "")
if not os.path.isdir(db) or len(pos) != 2 or "--output" not in opts:
    sys.exit(6)
if "--report" not in opts or "--unclassified-out" not in opts or "--classified-out" not in opts:
    sys.exit(7)
for p in pos:
    if not os.path.isfile(p):
        sys.exit(8)
    with gzip.open(p, "rt") as fh:
        n = sum(1 for _ in fh) // 4
def emit(pattern, suffix, mate, lines):
    return pattern.replace("#", f"_{mate}")
for mate in (1, 2):
    if os.environ.get("STUB_KRAKEN2_OMIT_UNCLASSIFIED") != "1":
        p = emit(opts["--unclassified-out"], "unclassified", mate, None)
        if os.environ.get("STUB_KRAKEN2_BAD_FASTQ") == "1":
            open(p, "w").write("@bad\nACGT\n")
        else:
            open(p, "w").write("".join(f"@u{i}\nACGT\n+\nIIII\n" for i in range(n)))
    p = emit(opts["--classified-out"], "classified", mate, None)
    open(p, "w").write("".join(f"@c{i}\nACGT\n+\nIIII\n" for i in range(1)))
report = opts["--report"]
if os.environ.get("STUB_KRAKEN2_OMIT_REPORT") != "1":
    if os.environ.get("STUB_KRAKEN2_EMPTY_REPORT") == "1":
        open(report, "w").close()
    elif os.environ.get("STUB_KRAKEN2_BAD_REPORT") == "1":
        open(report, "w").write("badreport\n")
    else:
        open(report, "w").write(
            f"100.00\t{n * 2}\t0\tU\t0\tunclassified\n"
            f"  0.00\t{n * 2}\t{n * 2}\tS\t2697049\tSevere acute respiratory syndrome coronavirus 2\n")
"""


PIGZ_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "pigz", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_PIGZ_FAIL") == "1":
    sys.exit(2)
files = []
i = 0
while i < len(args):
    a = args[i]
    if a == "-p":
        i += 2
        continue
    if a.startswith("-"):
        i += 1
        continue
    files.append(a)
    i += 1
if not files:
    sys.exit(3)
if "-t" in args:
    for f in files:
        try:
            with gzip.open(f, "rb") as fh:
                fh.read()
        except Exception:
            sys.exit(1)
else:
    for f in files:
        if not os.path.isfile(f):
            sys.exit(4)
        data = open(f, "rb").read()
        open(f + ".gz", "wb").write(gzip.compress(data))
        os.unlink(f)
"""


MOSDEPTH_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "mosdepth", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_MOSDEPTH_FAIL") == "1":
    sys.exit(2)
prefix = args[-2]
bam = args[-1]
if not os.path.isfile(bam):
    sys.exit(3)
os.makedirs(os.path.dirname(prefix), exist_ok=True)
omit = os.environ.get("STUB_MOSDEPTH_OMIT", "")
empty = os.environ.get("STUB_MOSDEPTH_EMPTY", "")
corrupt_bed = os.environ.get("STUB_MOSDEPTH_CORRUPT_BED", "")
files = {
    prefix + ".mosdepth.summary.txt":
        "chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t16\t16\t1\t0\t2\n",
    prefix + ".mosdepth.global.dist.txt": "0\t1.00\n",
    prefix + ".per-base.bed.gz": gzip.compress(b"chr1\t1\t10\t5\n"),
    prefix + ".regions.bed.gz": gzip.compress(b"chr1\t1\t10\t5\n"),
}
for path, content in files.items():
    base = os.path.basename(path)
    if omit and omit in base:
        continue
    if empty and empty in base:
        open(path, "wb").close()
        continue
    if os.environ.get("STUB_MOSDEPTH_BAD_SUMMARY") == "1" and base.endswith("summary.txt"):
        open(path, "w").write("badheader\t1\t2\n")
        continue
    if corrupt_bed and corrupt_bed in base and base.endswith(".gz"):
        open(path, "wb").write(b"notgzip\n")
        continue
    open(path, "wb").write(content if isinstance(content, bytes) else content.encode())
"""


FREYJA_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "freyja", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_FREYJA_FAIL") == "1":
    sys.exit(2)
if args[:1] == ["variants"]:
    def opt(name):
        return args[args.index(name) + 1] if name in args else None
    ref = opt("--ref")
    var = opt("--variants")
    depth = opt("--depths")
    bam = args[-1]
    if not ref or not os.path.isfile(ref) or not os.path.isfile(bam):
        sys.exit(3)
    if not var or not depth:
        sys.exit(4)
    if os.environ.get("STUB_FREYJA_OMIT") == "variants":
        pass
    elif os.environ.get("STUB_FREYJA_EMPTY") == "variants":
        open(var, "w").close()
    elif os.environ.get("STUB_FREYJA_CORRUPT") == "variants":
        open(var, "w").write("not a tsv\n")
    else:
        open(var, "w").write("POS\tREF\tALT\tALT_DP\tREF_DP\n241\tC\tT\t35\t65\n")
    if os.environ.get("STUB_FREYJA_OMIT") == "depth":
        pass
    elif os.environ.get("STUB_FREYJA_EMPTY") == "depth":
        open(depth, "w").close()
    elif os.environ.get("STUB_FREYJA_CORRUPT") == "depth":
        open(depth, "w").write("not a tsv\n")
    else:
        open(depth, "w").write("POS\tDEPTH\n241\t100\n")
    sys.exit(0)
if args[:1] == ["update"]:
    outdir = args[args.index("--outdir") + 1] if "--outdir" in args else ""
    if not outdir or not os.path.isdir(outdir):
        sys.exit(5)
    payload = {
        "usher_barcodes.feather": "ARROW1\nstub-barcodes\n",
        "lineages.yml": "lineages:\n  - B.1\n",
        "curated_lineages.json": '{"B.1": "B.1"}\n',
        "extra_unused.txt": "discard me\n",
    }
    omit = os.environ.get("STUB_FREYJA_UPDATE_OMIT", "")
    empty = os.environ.get("STUB_FREYJA_UPDATE_EMPTY", "")
    for name, text in payload.items():
        if omit and omit in name:
            continue
        if empty and empty in name:
            open(os.path.join(outdir, name), "w").close()
            continue
        if os.environ.get("STUB_FREYJA_UPDATE_CORRUPT_JSON") == "1" and name == "curated_lineages.json":
            open(os.path.join(outdir, name), "w").write("not-json\n")
            continue
        open(os.path.join(outdir, name), "w").write(text)
    sys.exit(0)
sys.exit(6)
"""


SNPEFF_ANN_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "snpEff", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SNPEFF_FAIL") == "1":
    sys.exit(4)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
if "genome" not in args or not opt("-config") or not opt("-dataDir") or not opt("-csvStats"):
    sys.exit(2)
if not os.path.isfile(opt("-config")) or not os.path.isdir(opt("-dataDir")):
    sys.exit(3)
vcf = [a for a in args if a.endswith(".vcf.gz")]
if len(vcf) != 1 or not os.path.isfile(vcf[0]):
    sys.exit(5)
if os.environ.get("STUB_SNPEFF_CORRUPT_VCF") == "1":
    sys.stdout.write("not a vcf\n")
    sys.exit(0)
with gzip.open(vcf[0], "rt") as fh:
    records = sum(1 for line in fh if line and not line.startswith("#"))
if os.environ.get("STUB_SNPEFF_OMIT_VCF") != "1":
    sys.stdout.write(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=100>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr1\t241\t.\tC\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|S\tGT\t0/1\n"
    )
csvp = opt("-csvStats")
if os.environ.get("STUB_SNPEFF_EMPTY_CSV") == "1":
    open(csvp, "w").close()
else:
    open(csvp, "w").write(
        "Variant,Chromosome,Position,Reference,Alternative,Effects\n"
        f"chr1:241 C>T,chr1,241,C,T,missense_variant ({records})\n")
if os.environ.get("STUB_SNPEFF_EMPTY_SUMMARY") == "1":
    open("snpEff_summary.html", "w").close()
elif os.environ.get("STUB_SNPEFF_BAD_SUMMARY") == "1":
    open("snpEff_summary.html", "w").write("not html\n")
elif os.environ.get("STUB_SNPEFF_NON_SNPEFF_HTML") == "1":
    open("snpEff_summary.html", "w").write(
        "<!DOCTYPE html><html><body><h1>other report</h1>"
        "<table></table></body></html>\n")
else:
    # Upstream snpEff_summary.ftl (v4.3t and v5.1) renders an HTML fragment
    # without <html>/<head>/<body>; model that shape.
    open("snpEff_summary.html", "w").write(
        "<style>\n.histo { table-layout:fixed; }\n</style>\n"
        "<!-- SnpEff summary statistics -->\n"
        "<center>\n<div class=\"main\">\n"
        "<center> <h3> SnpEff: Variant analysis </h3> </center>\n"
        "<b>Summary</b><p>\n"
        "<table border=0>\n"
        "\t<tr> <td> <b> Genome </b> </td> <td> stub </td> </tr>\n"
        "\t<tr> <td> <b> SnpEff version </b> </td> <td> <pre>stub</pre> </td> </tr>\n"
        f"\t<tr> <td> <b> Number of variants processed </b> </td> <td> {records} </td> </tr>\n"
        "</table>\n</div>\n</center>\n")
if os.environ.get("STUB_SNPEFF_OMIT_SUMMARY") == "1":
    os.unlink("snpEff_summary.html")
"""


SNPSIFT_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "SnpSift", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SNPSIFT_FAIL") == "1":
    sys.exit(3)
if "extractFields" not in args or "-s" not in args or "-e" not in args:
    sys.exit(2)
vcf = args[args.index("extractFields") + 5] if False else None
pos = [a for a in args if a.endswith(".vcf.gz")]
if len(pos) != 1 or not os.path.isfile(pos[0]):
    sys.exit(4)
with gzip.open(pos[0], "rt") as fh:
    records = sum(1 for line in fh if line and not line.startswith("#"))
if os.environ.get("STUB_SNPSIFT_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_SNPSIFT_BAD_HEADER") == "1":
    sys.stdout.write("BAD\tHEADER\nchr1\t241\n")
    sys.exit(0)
if os.environ.get("STUB_SNPSIFT_EMPTY_FORCE") == "1" or records == 0:
    sys.exit(0)
sys.stdout.write(
    "CHROM\tPOS\tREF\tALT\tANN[*].GENE\tANN[*].GENEID\tANN[*].IMPACT\n"
    "chr1\t241\tC\tT\tS\tgene-S\tMODERATE\n")
"""


BGZIP_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bgzip", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_BGZIP_FAIL") == "1":
    sys.exit(2)
inputs = [a for a in args if not a.startswith("-") and not a.isdigit()]
if len(inputs) != 1 or not os.path.isfile(inputs[0]):
    sys.exit(3)
sys.stdout.buffer.write(gzip.compress(open(inputs[0], "rb").read()))
"""


TABIX_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "tabix", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_TABIX_FAIL") == "1":
    sys.exit(2)
vcf = [a for a in args if a.endswith(".vcf.gz")]
if len(vcf) != 1 or not os.path.isfile(vcf[0]):
    sys.exit(3)
gzip.open(vcf[0], "rb").read()
if os.environ.get("STUB_TABIX_OMIT") != "1":
    open(vcf[0] + ".tbi", "w").write("TBI\n")
"""


BCFTOOLS_STATS_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "bcftools", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_BCFTOOLS_STATS_FAIL") == "1":
    sys.exit(2)
if args[:1] != ["stats"] or len(args) != 2:
    sys.exit(3)
vcf = args[1]
if not os.path.isfile(vcf):
    sys.exit(4)
gzip.open(vcf, "rb").read()
if os.environ.get("STUB_BCFTOOLS_STATS_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_BCFTOOLS_STATS_BAD_HEADER") == "1":
    sys.stdout.write("not bcftools stats\n")
    sys.exit(0)
sys.stdout.write(
    "# This file was produced by bcftools stats\n"
    "SN\t0\tnumber of records:\t4\n"
    "TSTV\t0\t4\t2\t2\t4\t0\n")
"""


PANGOLIN_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({
            "tool": "pangolin", "args": args, "cwd": os.getcwd(),
            "XDG_CACHE_HOME": os.environ.get("XDG_CACHE_HOME"),
        }) + "\n")
if os.environ.get("STUB_PANGOLIN_FAIL") == "1":
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
fasta = args[0] if args else ""
db = opt("--datadir")
out = opt("--outfile")
if not fasta or not os.path.isfile(fasta):
    sys.exit(3)
if not opt("--threads") or not db or not os.path.isdir(db) or not out:
    sys.exit(4)
cache = os.environ.get("XDG_CACHE_HOME", "")
if not cache or not os.path.isdir(cache):
    sys.exit(5)
if os.environ.get("STUB_PANGOLIN_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_PANGOLIN_EMPTY") == "1":
    open(out, "w").close()
    sys.exit(0)
if os.environ.get("STUB_PANGOLIN_BAD_HEADER") == "1":
    open(out, "w").write("other,columns\nS1,B.1\n")
    sys.exit(0)
name = os.path.basename(fasta).split(".")[0]
open(out, "w").write(
    "taxon,lineage,conflict,notes\n"
    f"{name},B.1.617.2,0.99,stub\n")
"""


NEXTCLADE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "nextclade", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_NEXTCLADE_FAIL") == "1":
    sys.exit(2)
if args[:1] != ["run"]:
    sys.exit(3)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
dataset = opt("--input-dataset")
outdir = opt("--output-all")
basename = opt("--output-basename")
fasta = args[-1]
if not opt("--jobs") or not dataset or not os.path.isdir(dataset):
    sys.exit(4)
if not outdir or not os.path.isdir(outdir) or not basename:
    sys.exit(5)
if not os.path.isfile(fasta) or not open(fasta).read().startswith(">"):
    sys.exit(6)
if os.environ.get("STUB_NEXTCLADE_OMIT") == "1":
    sys.exit(0)
csvp = os.path.join(outdir, basename + ".csv")
if os.environ.get("STUB_NEXTCLADE_EMPTY") == "1":
    open(csvp, "w").close()
elif os.environ.get("STUB_NEXTCLADE_BAD_HEADER") == "1":
    open(csvp, "w").write("foo;bar\n1;2\n")
else:
    open(csvp, "w").write(
        "seqName;clade;qc.overallScore\n"
        f"{basename};20I;0.99\n")
for ext in ("tsv", "json", "html", "fasta"):
    open(os.path.join(outdir, basename + "." + ext), "w").write("extra\n")
"""


ASSEMBLER_STUB_COMMON = r"""
import gzip, json, os, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args, "cwd": os.getcwd()}) + "\n")
"""

SPADES_STUB = ASSEMBLER_STUB_COMMON + r"""
if os.environ.get("STUB_SPADES_FAIL") == "1":
    sys.exit(6)
if "--rnaviral" not in args and "--isolate" not in args and "--careful" not in args:
    sys.exit(2)
for flag in ("--threads", "--memory", "-1", "-2", "-o"):
    if flag not in args:
        sys.exit(3)
pairs = {args[i]: args[i + 1] for i in range(len(args) - 1)
         if args[i] in ("--threads", "--memory", "-1", "-2", "-o")}
for k in ("-1", "-2"):
    if not os.path.isfile(pairs[k]):
        sys.exit(4)
omit = os.environ.get("STUB_SPADES_OMIT", "")
no_asm = os.environ.get("STUB_SPADES_NO_ASSEMBLY") == "1"
payload = {
    "spades.log": f"SPAdes log threads={pairs['--threads']} memory={pairs['--memory']}\n",
    "scaffolds.fasta": ">NODE_1_length_10\nACGTACGTAC\n",
    "contigs.fasta": ">NODE_1\nACGT\n",
    "assembly_graph_with_scaffolds.gfa": "H\tVN:Z:1.0\nS\t1\tACGT\t*\n",
}
if os.environ.get("STUB_SPADES_EMPTY_LOG") == "1":
    open("spades.log", "w").close()
    payload.pop("spades.log", None)
if no_asm:
    for k in ("scaffolds.fasta", "contigs.fasta", "assembly_graph_with_scaffolds.gfa"):
        payload.pop(k, None)
if os.environ.get("STUB_SPADES_CORRUPT") in ("scaffolds", "contigs"):
    key = "scaffolds.fasta" if os.environ["STUB_SPADES_CORRUPT"] == "scaffolds" else "contigs.fasta"
    payload[key] = "not fasta\n"
if os.environ.get("STUB_SPADES_CORRUPT") == "gfa":
    payload["assembly_graph_with_scaffolds.gfa"] = "not gfa\n"
for name, text in payload.items():
    if omit and omit in name:
        continue
    open(name, "w").write(text)
"""


UNICYCLER_STUB = ASSEMBLER_STUB_COMMON + r"""
if os.environ.get("STUB_UNICYCLER_FAIL") == "1":
    sys.exit(6)
for flag in ("--threads", "-1", "-2", "--out"):
    if flag not in args:
        sys.exit(2)
pairs = {args[i]: args[i + 1] for i in range(len(args) - 1)
         if args[i] in ("--threads", "-1", "-2", "--out")}
for k in ("-1", "-2"):
    if not os.path.isfile(pairs[k]):
        sys.exit(3)
omit = os.environ.get("STUB_UNICYCLER_OMIT", "")
no_asm = os.environ.get("STUB_UNICYCLER_NO_ASSEMBLY") == "1"
payload = {
    "unicycler.log": f"Unicycler log threads={pairs['--threads']}\n",
    "assembly.fasta": ">CONTIG_1_length_8\nACGTACGT\n",
    "assembly.gfa": "H\tVN:Z:1.0\nS\t1\tACGT\t*\n",
}
if os.environ.get("STUB_UNICYCLER_EMPTY_LOG") == "1":
    open("unicycler.log", "w").close()
    payload.pop("unicycler.log", None)
if no_asm:
    for k in ("assembly.fasta", "assembly.gfa"):
        payload.pop(k, None)
if os.environ.get("STUB_UNICYCLER_CORRUPT") in ("fasta", "gfa"):
    key = "assembly.fasta" if os.environ["STUB_UNICYCLER_CORRUPT"] == "fasta" else "assembly.gfa"
    payload[key] = "not fasta\n"
for name, text in payload.items():
    if omit and omit in name:
        continue
    open(name, "w").write(text)
"""


MINIA_STUB = ASSEMBLER_STUB_COMMON + r"""
if os.environ.get("STUB_MINIA_FAIL") == "1":
    sys.exit(6)
need = [("-kmer-size", "31"), ("-abundance-min", "20"), ("-nb-cores", None), ("-in", None), ("-out", None)]
for flag, value in need:
    if flag not in args:
        sys.exit(2)
    if value is not None and args[args.index(flag) + 1] != value:
        sys.exit(3)
infile = args[args.index("-in") + 1]
outprefix = args[args.index("-out") + 1]
if not os.path.isfile(infile):
    sys.exit(4)
paths = [line.strip() for line in open(infile) if line.strip()]
if len(paths) != 2 or not all(os.path.isfile(p) for p in paths):
    sys.exit(5)
omit = os.environ.get("STUB_MINIA_OMIT", "")
payload = {
    outprefix + ".contigs.fa": ">contig_1\nACGTACGT\n",
    outprefix + ".unitigs.fa": ">unitig_1\nACGT\n",
}
for ext in (".contigs.fa", ".unitigs.fa"):
    key = outprefix + ext
    if os.environ.get("STUB_MINIA_NO_CONTIGS") == "1" and ext == ".contigs.fa":
        payload.pop(key, None)
if os.environ.get("STUB_MINIA_CORRUPT") == "unitigs":
    payload[outprefix + ".unitigs.fa"] = "not fasta\n"
if os.environ.get("STUB_MINIA_CORRUPT") == "contigs":
    payload[outprefix + ".contigs.fa"] = "not fasta\n"
for name, text in payload.items():
    if omit and omit in name:
        continue
    if os.environ.get("STUB_MINIA_EMPTY") and os.environ["STUB_MINIA_EMPTY"] in name:
        open(name, "w").close()
        continue
    open(name, "w").write(text)
if os.environ.get("STUB_MINIA_OMIT") != ".h5":
    h5 = outprefix + ".h5"
    if os.environ.get("STUB_MINIA_EMPTY", "").endswith(".h5"):
        open(h5, "wb").close()
    elif os.environ.get("STUB_MINIA_CORRUPT") == "h5":
        open(h5, "wb").write(b"not an hdf5 file\n")
    else:
        open(h5, "wb").write(b"\x89HDF\r\n\x1a\n" + b"stub-h5-data\n")
"""


PYCOQC_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "pycoqc", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_PYCOQC_FAIL") == "1":
    sys.exit(2)
opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a in ("--summary_file", "-f", "--json_outfile", "-j",
             "--html_outfile", "-o"):
        if i + 1 >= len(args):
            sys.exit(3)
        opts[a] = args[i + 1]
        i += 2
    else:
        sys.stderr.write("unrecognized pycoQC argument: " + a + "\n")
        sys.exit(4)
summary = opts.get("--summary_file") or opts.get("-f")
out = opts.get("--json_outfile") or opts.get("-j")
html = opts.get("--html_outfile") or opts.get("-o")
if not summary or not os.path.isfile(summary) or not out or not html:
    sys.exit(5)
with open(summary) as fh:
    rows = [line for line in fh if line.strip()]
reads = max(len(rows) - 1, 0)
if os.environ.get("STUB_PYCOQC_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_PYCOQC_OMIT_HTML") == "1":
    open(out, "w").write(json.dumps({
        "summary": {"total_reads": reads, "mean_read_length": 5.0},
        "reads": [{"read_id": i, "length": 5} for i in range(reads)],
    }))
    sys.exit(0)
if os.environ.get("STUB_PYCOQC_BAD_HTML") == "1":
    open(out, "w").write(json.dumps({
        "summary": {"total_reads": reads, "mean_read_length": 5.0},
        "reads": [{"read_id": i, "length": 5} for i in range(reads)],
    }))
    open(html, "w").write("not html\n")
    sys.exit(0)
if os.environ.get("STUB_PYCOQC_EMPTY") == "1":
    open(out, "w").close()
    open(html, "w").write("<html>stub</html>\n")
elif os.environ.get("STUB_PYCOQC_CORRUPT") == "1":
    open(out, "w").write("not-json\n")
    open(html, "w").write("<html>stub</html>\n")
elif os.environ.get("STUB_PYCOQC_EMPTY_OBJECT") == "1":
    open(out, "w").write("{}\n")
    open(html, "w").write("<html>stub</html>\n")
else:
    open(out, "w").write(json.dumps({
        "summary": {"total_reads": reads, "mean_read_length": 5.0},
        "reads": [{"read_id": i, "length": 5} for i in range(reads)],
    }))
    open(html, "w").write("<html><body>pycoQC stub</body></html>\n")
"""


NANOPLOT_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"tool": "NanoPlot", "args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_NANOPLOT_FAIL") == "1":
    sys.exit(2)
opts = {}
i = 0
while i < len(args):
    a = args[i]
    if a in ("--fastq", "--outdir", "--threads"):
        if i + 1 >= len(args):
            sys.exit(3)
        opts[a] = args[i + 1]
        i += 2
    else:
        sys.stderr.write("unrecognized NanoPlot argument: " + a + "\n")
        sys.exit(4)
fastq = opts.get("--fastq")
outdir = opts.get("--outdir")
if not fastq or not os.path.isfile(fastq) or not outdir or not os.path.isdir(outdir):
    sys.exit(5)
with gzip.open(fastq, "rt") as fh:
    lines = fh.read().splitlines()
lengths = [len(lines[i + 1]) for i in range(0, len(lines), 4)]
if not lengths:
    sys.exit(6)
mean = round(sum(lengths) / len(lengths), 1)
stats = os.path.join(outdir, "NanoStats.txt")
if os.environ.get("STUB_NANOPLOT_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_NANOPLOT_EMPTY") == "1":
    open(stats, "w").close()
elif os.environ.get("STUB_NANOPLOT_BAD") == "1":
    open(stats, "w").write("bad stats\n")
else:
    open(stats, "w").write(
        "General summary:\n"
        f"Number of reads:     {float(len(lengths)):.1f}\n"
        f"Mean read length:    {mean:.1f}\n"
        "Median read length:  4.0\n")
open(os.path.join(outdir, "NanoPlot-report.html"), "w").write("<html>extra</html>\n")
open(os.path.join(outdir, "Length_Histogram_Weighted.html"), "w").write("<html>extra</html>\n")
"""


def make_fastq(n, seq="ACGT"):
    return "".join(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n" for i in range(n))


def read_calls(log):
    return [json.loads(line) for line in Path(log).read_text().splitlines()]


class Phase3Base(RuleShellTestBase):
    def setUp(self):
        super().setUp()
        self.tmpdir = self.wd.root / "tmp"
        self.tmpdir.mkdir(exist_ok=True)
        self.wd.env["TMPDIR"] = str(self.tmpdir)

    def reset(self):
        try:
            self._tmp.cleanup()
        except Exception:
            pass
        self.setUp()

    def args_log(self, name="args.log"):
        log = self.wd.root / name
        return {"STUB_ARGS_LOG": str(log)}, log

    def assert_scratch_clean(self):
        self.assertEqual(list(self.tmpdir.iterdir()), [],
                         f"scratch leftover under {self.tmpdir}")

    def assert_tmp_path(self, path, label, suffix=""):
        p = Path(path)
        self.assertTrue(str(p).startswith(str(self.tmpdir) + os.sep), path)
        rel = p.relative_to(self.tmpdir)
        self.assertTrue(rel.parts[0].startswith(label),
                        f"{p} not under {label}* scratch dir")
        if suffix:
            self.assertTrue(str(p).endswith(suffix), f"{p} does not end with {suffix}")

    def run_custom_shell(self, shell, env_extra=None):
        script = self.wd.root / "_mutated_rule.sh"
        script.write_text(shell)
        env = self.wd.env.copy()
        if env_extra:
            env.update({k: str(v) for k, v in env_extra.items()})
        return subprocess.run(["bash", str(script)], cwd=self.wd.root, env=env,
                              capture_output=True, text=True, timeout=120)

    @staticmethod
    def remove_guard_lines(shell, rule):
        kept = []
        removed = 0
        marker = f'|| {{ echo "{rule}:'
        for line in shell.splitlines(keepends=True):
            if marker in line:
                removed += 1
                kept.append(":\n")
                continue
            kept.append(line)
        assert removed > 0, f"no guard lines found for {rule}"
        return "".join(kept), removed

    def remove_clear_line(self, shell, markers):
        candidates = [line for line in shell.splitlines(keepends=True)
                      if line.startswith("rm -")]
        self.assertEqual(len(candidates), 1, candidates)
        line = candidates[0]
        for marker in markers:
            self.assertIn(marker, line)
        return shell.replace(line, ":\n", 1)

    def expand_shell(self, rule, **kwargs):
        shell, _, _, _ = self.wd.expand(rule, **kwargs)
        return shell

    def assert_outputs_absent(self, outputs):
        for rel in outputs:
            self.assert_no_path(rel)


# ---------------------------------------------------------------------------
# cat_fastq
# ---------------------------------------------------------------------------

class CatFastqTests(Phase3Base):
    OUTS = ["fastp/S1_1.fastq.gz", "fastp/S1_2.fastq.gz"]

    def test_concatenates_reads_and_replaces_stale(self):
        r1 = gzip.open(self.wd.root / "test/fixtures/raw/S1_R1.fastq.gz", "rt").read()
        r2 = gzip.open(self.wd.root / "test/fixtures/raw/S1_R2.fastq.gz", "rt").read()
        self.assertTrue(r1 and r2)
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("cat_fastq")
        self.assertEqual(gzip.open(self.wd.root / self.OUTS[0], "rt").read(), r1)
        self.assertEqual(gzip.open(self.wd.root / self.OUTS[1], "rt").read(), r2)
        self.assert_scratch_clean()

    def test_fastq_record_count_contract(self):
        # Malformed partial records (line count not divisible by 4) fail closed.
        for bad_lines in ("@r1\nACGT\n+\n", "@r1\nACGT\n+\nIIII\n@r2\nACGT\n"):
            with self.subTest(bad_lines=bad_lines):
                self.reset()
                self.write_gz("bad_count_raw/S1_R1.fastq.gz", bad_lines)
                self.write_gz("bad_count_raw/S1_R2.fastq.gz", make_fastq(1))
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                proc, _, _ = self.assert_run_fails(
                    "cat_fastq", config={"raw_dir": "bad_count_raw"})
                self.assertIn("not a multiple of 4", proc.stderr)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()
        # A valid zero-record gzip FASTQ is a legitimate empty edge.
        self.reset()
        self.write_gz("empty_gzip_raw/S1_R1.fastq.gz", "")
        self.write_gz("empty_gzip_raw/S1_R2.fastq.gz", "")
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("cat_fastq", config={"raw_dir": "empty_gzip_raw"})
        for rel in self.OUTS:
            with gzip.open(self.wd.root / rel, "rt") as fh:
                self.assertEqual(fh.read(), "")
        self.assert_scratch_clean()

    def test_absolute_raw_dir(self):
        self.write_gz("abs_raw/S1_R1.fastq.gz", make_fastq(2))
        self.write_gz("abs_raw/S1_R2.fastq.gz", make_fastq(3))
        abs_raw = str(self.wd.root / "abs_raw")
        self.assert_run_ok("cat_fastq", config={"raw_dir": abs_raw})
        with gzip.open(self.wd.root / self.OUTS[0], "rt") as fh:
            self.assertEqual(fh.read(), make_fastq(2))
        with gzip.open(self.wd.root / self.OUTS[1], "rt") as fh:
            self.assertEqual(fh.read(), make_fastq(3))
        self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_inputs_fail_closed(self):
        self.write("bad_raw/S1_R1.fastq.gz", "not-gzip\n")
        self.write("bad_raw/S1_R2.fastq.gz", "not-gzip\n")
        self.write("empty_raw/S1_R1.fastq.gz", "")
        self.write("empty_raw/S1_R2.fastq.gz", "")
        for raw_dir, marker in (("no_such_raw", "missing"), ("bad_raw", "corrupt"),
                                ("empty_raw", "empty")):
            with self.subTest(case=marker):
                self.reset()
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                proc, _, _ = self.assert_run_fails(
                    "cat_fastq", config={"raw_dir": raw_dir})
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        self.write("bad_raw/S1_R1.fastq.gz", "not-gzip\n")
        self.write("bad_raw/S1_R2.fastq.gz", "not-gzip\n")
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("cat_fastq", config={"raw_dir": "bad_raw"})
        mutated = self.remove_clear_line(shell, self.OUTS)
        proc = self.run_custom_shell(mutated)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.OUTS:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_corrupt_gzip(self):
        self.write("bad_raw/S1_R1.fastq.gz", "not-gzip\n")
        self.write("bad_raw/S1_R2.fastq.gz", "not-gzip\n")
        shell = self.expand_shell("cat_fastq", config={"raw_dir": "bad_raw"})
        mutated, removed = self.remove_guard_lines(shell, "cat_fastq")
        self.assertGreaterEqual(removed, 4)
        proc = self.run_custom_shell(mutated)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.read(self.OUTS[0]), "not-gzip\n")
        self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# fastqc_raw / fastqc_trim / fastqc_primers
# ---------------------------------------------------------------------------

class FastqcTests(Phase3Base):
    CASES = (
        ("fastqc_raw", "raw",
         ["test/fixtures/raw/S1_R1.fastq.gz", "test/fixtures/raw/S1_R2.fastq.gz"],
         "results/fastqc/raw",
         ["S1_1_fastqc.html", "S1_2_fastqc.html", "S1_1_fastqc.zip", "S1_2_fastqc.zip"],
         "S1_fqraw"),
        ("fastqc_trim", "trim",
         ["fastp/S1_1.fastp.fastq.gz", "fastp/S1_2.fastp.fastq.gz"],
         "results/fastqc/trim",
         ["S1_1_fastqc.html", "S1_2_fastqc.html", "S1_1_fastqc.zip", "S1_2_fastqc.zip"],
         "S1_fqtrim"),
        ("fastqc_primers", "primer",
         ["assembly/cutadapt/S1_1.trim.fastq.gz", "assembly/cutadapt/S1_2.trim.fastq.gz"],
         "results/assembly/cutadapt/fastqc",
         ["S1.primer_trim_1_fastqc.html", "S1.primer_trim_2_fastqc.html",
          "S1.primer_trim_1_fastqc.zip", "S1.primer_trim_2_fastqc.zip"],
         "S1.primer_trim"),
    )

    def _setup(self, rule, mode, inputs, outdir, names, prefix):
        self.py_stub("fastqc", FASTQC_STUB)
        if mode != "raw":
            self.write_gz(inputs[0], make_fastq(5))
            self.write_gz(inputs[1], make_fastq(4))
        self.outs = [f"{outdir}/{n}" for n in names]
        env, log = self.args_log("fastqc.log")
        return env, log

    def test_args_outputs_numeric_and_out_dir(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                self.assert_run_ok(rule, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                call = calls[0]
                args = call["args"]
                self.assertEqual(args[:6], ["--quiet", "--threads", "2",
                                            "--memory", "6144", "--outdir"])
                self.assert_tmp_path(args[6], rule + "_S1")
                self.assert_tmp_path(args[7], rule + "_S1", f"{prefix}_1.fastq.gz")
                self.assert_tmp_path(args[8], rule + "_S1", f"{prefix}_2.fastq.gz")
                self.assertEqual(len(args), 9)
                for rel in self.outs:
                    self.assertTrue(self.wd.exists(rel), rel)
                # FastQC HTML reports the read count from the linked input
                r1n = len(gzip.open(self.wd.root / inputs[0], "rt").read().splitlines()) // 4
                r2n = len(gzip.open(self.wd.root / inputs[1], "rt").read().splitlines()) // 4
                self.assertIn(f"Total sequences: {r1n}",
                              self.wd.read(self.outs[0]))
                self.assertIn(f"Total sequences: {r2n}",
                              self.wd.read(self.outs[1]))
                for rel in self.outs[2:]:
                    self.assertEqual(self.wd.path(rel).read_bytes()[:2], b"PK")
                self.assert_scratch_clean()
                # no root scratch symlinks left behind
                self.assert_no_path(f"{prefix}_1.fastq.gz")
                # out_dir relocation works
                alt = f"alt_results/{outdir.split('results/', 1)[1]}"
                alt_outs = [f"{alt}/{n}" for n in names]
                self.assert_run_ok(rule, config={"out_dir": "alt_results"}, env_extra=env)
                for rel in alt_outs:
                    self.assertTrue(self.wd.exists(rel), rel)
                self.assert_scratch_clean()

    def test_absolute_raw_dir_inputs_and_out_dir(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                abs_root = self.wd.root / "abs_results"
                config = {"out_dir": str(abs_root)}
                kwargs = {}
                if mode == "raw":
                    abs_raw = self.wd.root / "abs_raw"
                    abs_raw.mkdir(parents=True, exist_ok=True)
                    for rel in inputs:
                        (abs_raw / Path(rel).name).write_bytes(
                            (self.wd.root / rel).read_bytes())
                    config["raw_dir"] = str(abs_raw)
                else:
                    kwargs["input_override"] = {
                        i: str(self.wd.root / rel) for i, rel in enumerate(inputs)
                    }
                self.assert_run_ok(rule, config=config, env_extra=env, **kwargs)
                tail = outdir.split("results/", 1)[1]
                for name in names:
                    path = abs_root / tail / name
                    self.assertTrue(path.exists(), path)
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                env["STUB_FASTQC_FAIL"] = "1"
                for rel in self.outs:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_outputs_absent(self.outs)
                self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            for env_key, env_val in (
                ("STUB_FASTQC_OMIT", f"{prefix}_1_fastqc.html"),
                ("STUB_FASTQC_EMPTY", f"{prefix}_1_fastqc.html"),
                ("STUB_FASTQC_BAD_HTML", ".html"),
                ("STUB_FASTQC_BAD_ZIP", ".zip"),
            ):
                with self.subTest(rule=rule, mode=env_val):
                    self.reset()
                    env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                    env[env_key] = env_val
                    for rel in self.outs:
                        self.write(rel, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_outputs_absent(self.outs)
                    self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                env["STUB_FASTQC_FAIL"] = "1"
                for rel in self.outs:
                    self.write(rel, "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(shell, self.outs)
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                for rel in self.outs:
                    self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_empty_report(self):
        for rule, mode, inputs, outdir, names, prefix in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, mode, inputs, outdir, names, prefix)
                env["STUB_FASTQC_EMPTY"] = f"{prefix}_1_fastqc.html"
                shell = self.expand_shell(rule)
                mutated, removed = self.remove_guard_lines(shell, rule)
                self.assertGreaterEqual(removed, 4)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(self.wd.path(self.outs[0]).stat().st_size, 0)
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# fastp
# ---------------------------------------------------------------------------

class FastpTests(Phase3Base):
    OUTS = [
        "fastp/S1_1.fastp.fastq.gz", "fastp/S1_2.fastp.fastq.gz",
        "fastp/S1.fastp.json", "fastp/S1.fastp.html",
        "fastp/log/S1.fastp.log",
        "fastp/S1.paired.fail.fastq.gz",
        "fastp/S1_1.fail.fastq.gz", "fastp/S1_2.fail.fastq.gz",
    ]

    def _setup(self):
        self.py_stub("fastp", FASTP_STUB)
        self.write_gz("fastp/S1_1.fastq.gz", make_fastq(4))
        self.write_gz("fastp/S1_2.fastq.gz", make_fastq(4))
        return self.args_log("fastp.log")

    def test_args_outputs_numeric_and_both_save_fail_branches(self):
        for save_fail in (False, True):
            with self.subTest(save_trimmed_fail=save_fail):
                self.reset()
                env, log = self._setup()
                self.assert_run_ok("fastp", config={"save_trimmed_fail": save_fail},
                                   env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                self.assertEqual(args[0:2], ["--in1", args[1]])
                self.assert_tmp_path(args[1], "fastp_S1", "S1_fqp_1.fastq.gz")
                self.assertEqual(args[2:4], ["--in2", args[3]])
                self.assert_tmp_path(args[3], "fastp_S1", "S1_fqp_2.fastq.gz")
                self.assertEqual(args[4:8], ["--out1", args[5], "--out2", args[7]])
                self.assert_tmp_path(args[5], "fastp_S1", "S1_1.fastp.fastq.gz")
                self.assert_tmp_path(args[7], "fastp_S1", "S1_2.fastp.fastq.gz")
                self.assertEqual(args[8:12], ["--json", args[9], "--html", args[11]])
                self.assert_tmp_path(args[9], "fastp_S1", "S1.fastp.json")
                self.assert_tmp_path(args[11], "fastp_S1", "S1.fastp.html")
                idx = 12
                if save_fail:
                    self.assertEqual(args[idx:idx + 6], [
                        "--failed_out", args[idx + 1], "--unpaired1", args[idx + 3],
                        "--unpaired2", args[idx + 5]])
                    self.assert_tmp_path(args[idx + 1], "fastp_S1", "S1.paired.fail.fastq.gz")
                    self.assert_tmp_path(args[idx + 3], "fastp_S1", "S1_1.fail.fastq.gz")
                    self.assert_tmp_path(args[idx + 5], "fastp_S1", "S1_2.fail.fastq.gz")
                    idx += 6
                self.assertEqual(args[idx:], [
                    "--thread", "2", "--detect_adapter_for_pe",
                    "--cut_front", "--cut_tail", "--trim_poly_x",
                    "--cut_mean_quality", "30", "--qualified_quality_phred", "30",
                    "--unqualified_percent_limit", "10", "--length_required", "50",
                ])
                for rel in self.OUTS:
                    self.assertTrue(self.wd.exists(rel), rel)
                # numeric trimmed record count (4 input reads -> 3 passed)
                for rel in self.OUTS[:2]:
                    with gzip.open(self.wd.root / rel, "rt") as fh:
                        self.assertEqual(len(fh.read().splitlines()) // 4, 3)
                js = json.loads(self.wd.read(self.OUTS[2]))
                self.assertEqual(js["summary"]["before_filtering"]["total_reads"], 8)
                self.assertEqual(js["summary"]["after_filtering"]["total_reads"], 6)
                self.assertIn("fastp processed 4 reads", self.wd.read(self.OUTS[3]))
                self.assertIn("fastp: processed 4 reads", self.wd.read(self.OUTS[4]))
                expected_fail = {
                    "fastp/S1.paired.fail.fastq.gz": 1,  # failed mate (read2)
                    "fastp/S1_1.fail.fastq.gz": 1,        # passing mate (read1)
                    "fastp/S1_2.fail.fastq.gz": 0,        # read2 did not pass
                }
                for rel in self.OUTS[5:]:
                    with gzip.open(self.wd.root / rel, "rt") as fh:
                        text = fh.read()
                    expected = expected_fail[rel] if save_fail else 0
                    self.assertEqual(len(text.splitlines()) // 4, expected, rel)
                self.assert_scratch_clean()

    def test_absolute_input_paths(self):
        env, log = self._setup()
        paths = {
            0: str(self.wd.root / "fastp/S1_1.fastq.gz"),
            1: str(self.wd.root / "fastp/S1_2.fastq.gz"),
        }
        self.assert_run_ok("fastp", input_override=paths, env_extra=env)
        args = read_calls(log)[0]["args"]
        self.assert_tmp_path(args[1], "fastp_S1", "S1_fqp_1.fastq.gz")
        self.assert_tmp_path(args[3], "fastp_S1", "S1_fqp_2.fastq.gz")
        with gzip.open(self.wd.root / self.OUTS[0], "rt") as fh:
            self.assertEqual(len(fh.read().splitlines()) // 4, 3)
        self.assert_scratch_clean()

    def test_legitimate_zero_byte_and_empty_gzip_outputs(self):
        # A clean sample with save_trimmed_fail=true writes 0 failed reads
        # (0-byte fail/unpaired outputs) while trimmed reads are non-empty.
        for empty_gzip in (False, True):
            with self.subTest(case="clean", empty_gzip=empty_gzip):
                self.reset()
                env, log = self._setup()
                env["STUB_FASTP_CLEAN"] = "1"
                if empty_gzip:
                    env["STUB_FASTP_EMPTY_GZIP"] = "1"
                self.assert_run_ok("fastp", config={"save_trimmed_fail": True},
                                   env_extra=env)
                for rel in self.OUTS[:2]:
                    with gzip.open(self.wd.root / rel, "rt") as fh:
                        self.assertEqual(len(fh.read().splitlines()) // 4, 4)
                for rel in self.OUTS[5:]:
                    if empty_gzip:
                        with gzip.open(self.wd.root / rel, "rt") as fh:
                            self.assertEqual(fh.read(), "")
                    else:
                        self.assertEqual(self.wd.path(rel).stat().st_size, 0)
                js = json.loads(self.wd.read(self.OUTS[2]))
                self.assertEqual(js["summary"]["after_filtering"]["total_reads"], 8)
                self.assertEqual(js["filtering_result"]["failed_reads"], 0)
                self.assert_scratch_clean()
        # An all-filtered sample writes 0-byte trimmed outputs; upstream gates
        # downstream rules on reads_count > 0. Both-fail pairs are not routed
        # to failedOut/unpaired, so save_trimmed_fail=true also yields 0-byte
        # fail/unpaired outputs. Both save_trimmed_fail branches must accept
        # and publish these legitimate empty outputs.
        for save_fail in (False, True):
            for empty_gzip in (False, True):
                with self.subTest(case="all-filtered", save_fail=save_fail,
                                  empty_gzip=empty_gzip):
                    self.reset()
                    env, log = self._setup()
                    env["STUB_FASTP_ALL_FILTERED"] = "1"
                    if empty_gzip:
                        env["STUB_FASTP_EMPTY_GZIP"] = "1"
                    for rel in self.OUTS:
                        self.write(rel, "STALE\n")
                    self.assert_run_ok(
                        "fastp", config={"save_trimmed_fail": save_fail},
                        env_extra=env)
                    for rel in self.OUTS[:2]:
                        if empty_gzip:
                            with gzip.open(self.wd.root / rel, "rt") as fh:
                                self.assertEqual(fh.read(), "")
                        else:
                            self.assertEqual(self.wd.path(rel).stat().st_size, 0)
                    js = json.loads(self.wd.read(self.OUTS[2]))
                    self.assertEqual(js["summary"]["after_filtering"]["total_reads"], 0)
                    self.assertEqual(js["filtering_result"]["passed_filter_reads"], 0)
                    self.assertEqual(js["filtering_result"]["failed_reads"], 8)
                    for rel in self.OUTS[5:]:
                        if save_fail and not empty_gzip:
                            self.assertEqual(
                                self.wd.path(rel).stat().st_size, 0, rel)
                        else:
                            with gzip.open(self.wd.root / rel, "rt") as fh:
                                self.assertEqual(fh.read(), "", rel)
                    for rel in self.OUTS:
                        self.assertTrue(self.wd.exists(rel), rel)
                    self.assert_scratch_clean()

    def test_all_filtered_both_fail_zero_byte_fail_outputs(self):
        # Both-fail pairs are dropped from all fastp PE writers; with
        # save_trimmed_fail=true the fail/unpaired outputs are legitimate
        # 0-byte files, not missing or corrupt outputs.
        env, log = self._setup()
        env["STUB_FASTP_ALL_FILTERED"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("fastp", config={"save_trimmed_fail": True},
                           env_extra=env)
        for rel in self.OUTS[:2] + self.OUTS[5:]:
            self.assertEqual(self.wd.path(rel).stat().st_size, 0, rel)
        js = json.loads(self.wd.read(self.OUTS[2]))
        self.assertEqual(js["summary"]["after_filtering"]["total_reads"], 0)
        self.assertEqual(js["filtering_result"]["passed_filter_reads"], 0)
        self.assertEqual(js["filtering_result"]["failed_reads"], 8)
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_FASTP_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        proc, _, _ = self.assert_run_fails("fastp", env_extra=env)
        self.assertIn("fastp boom", proc.stderr)
        self.assert_outputs_absent(self.OUTS)
        self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        cases = (
            ("STUB_FASTP_OMIT", "S1.fastp.json", False),
            ("STUB_FASTP_EMPTY", "S1.fastp.json", False),
            ("STUB_FASTP_EMPTY", "S1.fastp.html", False),
            ("STUB_FASTP_CORRUPT", "S1_1.fastp.fastq.gz", False),
            ("STUB_FASTP_OMIT", "S1_1.fastp.fastq.gz", False),
            ("STUB_FASTP_EMPTY_LOG", "1", False),
            ("STUB_FASTP_OMIT", "S1.paired.fail.fastq.gz", True),
            ("STUB_FASTP_OMIT", "S1_1.fail.fastq.gz", True),
            ("STUB_FASTP_CORRUPT", "S1.paired.fail.fastq.gz", True),
            ("STUB_FASTP_CORRUPT", "S1_1.fail.fastq.gz", True),
        )
        for key, val, save_fail in cases:
            with self.subTest(key=key, val=val, save_fail=save_fail):
                self.reset()
                env, log = self._setup()
                env[key] = val
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("fastp", config={"save_trimmed_fail": save_fail},
                                      env_extra=env)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("fastp", env_extra=env)
        for rel in self.OUTS:
            self.assertNotEqual(self.wd.path(rel).read_bytes(), b"STALE\n", rel)
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_FASTP_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("fastp")
        mutated = self.remove_clear_line(shell, self.OUTS)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.OUTS:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_corrupt_outputs(self):
        for key, val in (("STUB_FASTP_EMPTY", "S1.fastp.json"),
                         ("STUB_FASTP_CORRUPT", "S1_1.fastp.fastq.gz")):
            with self.subTest(key=key, val=val):
                self.reset()
                env, log = self._setup()
                env[key] = val
                shell = self.expand_shell("fastp")
                mutated, removed = self.remove_guard_lines(shell, "fastp")
                self.assertGreaterEqual(removed, 10)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                if key == "STUB_FASTP_EMPTY":
                    self.assertEqual(self.wd.path(self.OUTS[2]).stat().st_size, 0)
                else:
                    self.assertEqual(self.wd.read(self.OUTS[0]), "not-gzip\n")
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# kraken2
# ---------------------------------------------------------------------------

class Kraken2Tests(Phase3Base):
    OUTS = [
        "kraken2/S1.kraken2.report.txt",
        "kraken2/S1.unclassified_1.fastq.gz",
        "kraken2/S1.unclassified_2.fastq.gz",
    ]

    def _setup(self):
        self.py_stub("kraken2", KRAKEN2_STUB)
        self.py_stub("pigz", PIGZ_STUB)
        self.write_gz("fastp/S1_1.fastp.fastq.gz", make_fastq(4))
        self.write_gz("fastp/S1_2.fastp.fastq.gz", make_fastq(4))
        self.write("reference/kraken2_db/hash.k2d", "HASH\n")
        return self.args_log("kraken2.log")

    def test_args_outputs_numeric_and_scratch_isolated(self):
        env, log = self._setup()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("kraken2", env_extra=env)
        calls = [c for c in read_calls(log) if c["tool"] == "kraken2"]
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[:4], ["--db", "reference/kraken2_db",
                                    "--threads", "2"])
        self.assertEqual(args[4:6], ["--report", args[5]])
        self.assert_tmp_path(args[5], "kraken2_S1", "S1.kraken2.report.txt")
        self.assertEqual(args[6:9], ["--gzip-compressed",
                                     "--unclassified-out", args[8]])
        self.assert_tmp_path(args[8], "kraken2_S1", "S1.unclassified#.fastq")
        self.assertEqual(args[9:11], ["--classified-out", args[10]])
        self.assert_tmp_path(args[10], "kraken2_S1", "S1.classified#.fastq")
        self.assertEqual(args[11:16], ["--output", "/dev/null", "--paired",
                                       "--report-zero-counts",
                                       "fastp/S1_1.fastp.fastq.gz"])
        self.assertEqual(args[16], "fastp/S1_2.fastp.fastq.gz")
        report = self.wd.read(self.OUTS[0])
        self.assertIn("\t8\t0\tU\t0\tunclassified", report)
        self.assertIn("Severe acute respiratory syndrome coronavirus 2", report)
        for rel in self.OUTS[1:]:
            with gzip.open(self.wd.root / rel, "rt") as fh:
                self.assertEqual(len(fh.read().splitlines()) // 4, 4)
        # scratch intermediates are not published beside inputs
        self.assert_no_path("S1.classified_1.fastq")
        self.assert_no_path("S1.unclassified_1.fastq.gz")
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_KRAKEN2_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_fails("kraken2", env_extra=env)
        self.assert_outputs_absent(self.OUTS)
        self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_fail_closed(self):
        cases = (
            ("STUB_KRAKEN2_OMIT_REPORT", "1"),
            ("STUB_KRAKEN2_EMPTY_REPORT", "1"),
            ("STUB_KRAKEN2_BAD_REPORT", "1"),
            ("STUB_KRAKEN2_OMIT_UNCLASSIFIED", "1"),
            ("STUB_KRAKEN2_BAD_FASTQ", "1"),
        )
        for key, val in cases:
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("kraken2", env_extra=env)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()
        with self.subTest(case="corrupt input gz"):
            self.reset()
            env, log = self._setup()
            self.write("fastp/S1_1.fastp.fastq.gz", "not-gzip\n")
            self.assert_run_fails("kraken2", env_extra=env)
            self.assertFalse(log.exists())
            self.assert_scratch_clean()
        with self.subTest(case="missing database"):
            self.reset()
            env, log = self._setup()
            import shutil
            shutil.rmtree(self.wd.root / "reference/kraken2_db")
            self.assert_run_fails("kraken2", env_extra=env)
            self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("kraken2", env_extra=env)
        self.assertIn("unclassified", self.wd.read(self.OUTS[0]))
        for rel in self.OUTS[1:]:
            with gzip.open(self.wd.root / rel, "rt") as fh:
                self.assertTrue(fh.read())
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_KRAKEN2_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("kraken2")
        mutated = self.remove_clear_line(shell, self.OUTS)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.OUTS:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_empty_report_and_bad_fastq(self):
        for key, val in (("STUB_KRAKEN2_EMPTY_REPORT", "1"),
                         ("STUB_KRAKEN2_BAD_FASTQ", "1")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                shell = self.expand_shell("kraken2")
                mutated, removed = self.remove_guard_lines(shell, "kraken2")
                self.assertGreaterEqual(removed, 5)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                if "EMPTY" in key:
                    self.assertEqual(self.wd.path(self.OUTS[0]).stat().st_size, 0)
                else:
                    with gzip.open(self.wd.root / self.OUTS[1], "rt") as fh:
                        self.assertEqual(len(fh.read().splitlines()), 2)
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# mosdepth_genome / mosdepth_amplicon
# ---------------------------------------------------------------------------

class MosdepthTests(Phase3Base):
    CASES = (
        ("mosdepth_genome",
         "variants/bowtie2/S1.analysis.sorted.bam",
         None,
         "variants/bowtie2/mosdepth/_work/genome",
         ["--threads", "2", "--fast-mode", "--by", "200"], "genome"),
        ("mosdepth_amplicon",
         "variants/bowtie2/S1.analysis.sorted.bam",
         "reference/primers.collapsed.bed",
         "variants/bowtie2/mosdepth/_work/amplicon",
         ["--threads", "2", "--fast-mode", "--use-median",
          "--thresholds", "0,1,10,50,100,500", "--by",
          "reference/primers.collapsed.bed"], "amplicon"),
    )

    def _setup(self, rule, bam, bed, outdir, flags, label):
        self.py_stub("mosdepth", MOSDEPTH_STUB)
        self.write(bam, "BAM\n")
        if bed:
            self.write(bed, "chr1\t1\t10\n")
        self.outdir = outdir
        # upstream mosdepth prefix {sample}: {sample}.mosdepth.summary.txt etc
        self.outs = [
            f"{outdir}/S1.mosdepth.summary.txt",
            f"{outdir}/S1.mosdepth.global.dist.txt",
            f"{outdir}/S1.per-base.bed.gz",
            f"{outdir}/S1.regions.bed.gz",
        ]
        self.bam = bam
        env, log = self.args_log("mosdepth.log")
        return env, log

    def test_args_outputs_numeric_and_scratch(self):
        for rule, bam, bed, outdir, flags, label in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, bam, bed, outdir, flags, label)
                for rel in self.outs:
                    self.write(rel, "STALE\n")
                self.assert_run_ok(rule, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                self.assertEqual(args[:-2], flags)
                self.assert_tmp_path(args[-2], rule + "_S1", "S1")
                self.assertEqual(args[-1], bam)
                self.assertEqual(
                    self.wd.read(self.outs[0]),
                    "chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t16\t16\t1\t0\t2\n")
                self.assertEqual(self.wd.read(self.outs[1]), "0\t1.00\n")
                for rel in self.outs[2:]:
                    with gzip.open(self.wd.root / rel, "rt") as fh:
                        self.assertEqual(fh.read(), "chr1\t1\t10\t5\n")
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for rule, bam, bed, outdir, flags, label in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, bam, bed, outdir, flags, label)
                env["STUB_MOSDEPTH_FAIL"] = "1"
                for rel in self.outs:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_outputs_absent(self.outs)
                self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_fail_closed(self):
        for rule, bam, bed, outdir, flags, label in self.CASES:
            for key, val in (
                ("STUB_MOSDEPTH_OMIT", "summary.txt"),
                ("STUB_MOSDEPTH_EMPTY", "summary.txt"),
                ("STUB_MOSDEPTH_BAD_SUMMARY", "1"),
                ("STUB_MOSDEPTH_CORRUPT_BED", "per-base.bed.gz"),
            ):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, bam, bed, outdir, flags, label)
                    env[key] = val
                    for rel in self.outs:
                        self.write(rel, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_outputs_absent(self.outs)
                    self.assert_scratch_clean()
            with self.subTest(rule=rule, case="missing input"):
                self.reset()
                env, log = self._setup(rule, bam, bed, outdir, flags, label)
                os.unlink(self.wd.root / bam)
                self.assert_run_fails(rule, env_extra=env)
                self.assert_scratch_clean()
            if bed:
                with self.subTest(rule=rule, case="missing bed"):
                    self.reset()
                    env, log = self._setup(rule, bam, bed, outdir, flags, label)
                    os.unlink(self.wd.root / bed)
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, bam, bed, outdir, flags, label in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, bam, bed, outdir, flags, label)
                env["STUB_MOSDEPTH_FAIL"] = "1"
                for rel in self.outs:
                    self.write(rel, "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(shell, self.outs)
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                for rel in self.outs:
                    self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_bad_summary_or_corrupt_bed(self):
        for rule, bam, bed, outdir, flags, label in self.CASES:
            for key, val in (("STUB_MOSDEPTH_BAD_SUMMARY", "1"),
                             ("STUB_MOSDEPTH_CORRUPT_BED", "per-base.bed.gz")):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, bam, bed, outdir, flags, label)
                    env[key] = val
                    shell = self.expand_shell(rule)
                    mutated, removed = self.remove_guard_lines(shell, rule)
                    self.assertGreaterEqual(removed, 5)
                    proc = self.run_custom_shell(mutated, env)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    if key == "STUB_MOSDEPTH_BAD_SUMMARY":
                        self.assertTrue(self.wd.read(self.outs[0]).startswith("badheader"))
                    else:
                        self.assertEqual(self.wd.path(self.outs[2]).read_bytes(), b"notgzip\n")
                    self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# freyja_variants / freyja_variants_wgs / freyja_variants_nanopore
# ---------------------------------------------------------------------------

class FreyjaVariantsTests(Phase3Base):
    CASES = (
        ("freyja_variants",
         ["variants/bowtie2/S1.analysis.sorted.bam", "reference/genome.fa"], 1),
        ("freyja_variants_wgs",
         ["variants/bowtie2/S1.analysis.sorted.bam", "reference/genome.fa"], 1),
        ("freyja_variants_nanopore",
         ["variants/artic_minion/S1.primertrimmed.rg.sorted.bam",
          "variants/artic_minion/S1.primertrimmed.rg.sorted.bam.bai",
          "reference/genome.fa"], 2),
    )
    OUTS = ["variants/freyja/variants/S1.variants.tsv",
            "variants/freyja/variants/S1.depth.tsv"]

    def _setup(self, rule, inputs, ref_idx):
        self.py_stub("freyja", FREYJA_STUB)
        for rel in inputs:
            self.write(rel, ">chr1\nACGT\n" if rel.endswith(".fa") else "DATA\n")
        return self.args_log("freyja.log")

    def test_args_outputs_numeric_and_scratch(self):
        for rule, inputs, ref_idx in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, inputs, ref_idx)
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_ok(rule, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                self.assertEqual(args[:2], ["variants", "--ref"])
                self.assertEqual(args[2], inputs[ref_idx])
                self.assertEqual(args[3], "--variants")
                self.assert_tmp_path(args[4], rule + "_S1", "S1.variants.tsv")
                self.assertEqual(args[5], "--depths")
                self.assert_tmp_path(args[6], rule + "_S1", "S1.depth.tsv")
                self.assertEqual(args[7], inputs[0])
                self.assertEqual(
                    self.wd.read(self.OUTS[0]),
                    "POS\tREF\tALT\tALT_DP\tREF_DP\n241\tC\tT\t35\t65\n")
                self.assertEqual(self.wd.read(self.OUTS[1]),
                                 "POS\tDEPTH\n241\t100\n")
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for rule, inputs, ref_idx in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, inputs, ref_idx)
                env["STUB_FREYJA_FAIL"] = "1"
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        for rule, inputs, ref_idx in self.CASES:
            for key, val in (
                ("STUB_FREYJA_OMIT", "variants"),
                ("STUB_FREYJA_EMPTY", "depth"),
                ("STUB_FREYJA_CORRUPT", "variants"),
            ):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, inputs, ref_idx)
                    env[key] = val
                    for rel in self.OUTS:
                        self.write(rel, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_outputs_absent(self.OUTS)
                    self.assert_scratch_clean()
            with self.subTest(rule=rule, case="missing input"):
                self.reset()
                env, log = self._setup(rule, inputs, ref_idx)
                os.unlink(self.wd.root / inputs[0])
                self.assert_run_fails(rule, env_extra=env)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, inputs, ref_idx in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, inputs, ref_idx)
                env["STUB_FREYJA_FAIL"] = "1"
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(shell, self.OUTS)
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                for rel in self.OUTS:
                    self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_corrupt_tsv(self):
        for rule, inputs, ref_idx in self.CASES:
            for key, val in (("STUB_FREYJA_EMPTY", "depth"),
                             ("STUB_FREYJA_CORRUPT", "variants")):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, inputs, ref_idx)
                    env[key] = val
                    shell = self.expand_shell(rule)
                    mutated, removed = self.remove_guard_lines(shell, rule)
                    self.assertGreaterEqual(removed, 3)
                    proc = self.run_custom_shell(mutated, env)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    if key == "STUB_FREYJA_EMPTY":
                        self.assertEqual(self.wd.path(self.OUTS[1]).stat().st_size, 0)
                    else:
                        self.assertEqual(self.wd.read(self.OUTS[0]), "not a tsv\n")
                    self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# freyja_update
# ---------------------------------------------------------------------------

class FreyjaUpdateTests(Phase3Base):
    def _setup(self):
        self.py_stub("freyja", FREYJA_STUB)
        return self.args_log("freyja_update.log")

    def _outs(self, db="reference/freyja_db"):
        return [f"{db}/usher_barcodes.feather", f"{db}/lineages.yml",
                f"{db}/curated_lineages.json"]

    def test_args_outputs_numeric_and_custom_db_name(self):
        for db in ("reference/freyja_db", "custom_freyja_db"):
            with self.subTest(db=db):
                self.reset()
                env, log = self._setup()
                outs = self._outs(db)
                for rel in outs:
                    self.write(rel, "STALE\n")
                self.write(f"{db}/keep.txt", "KEEP\n")
                self.assert_run_ok("freyja_update",
                                   config={"freyja_db_name": db}, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                self.assertEqual(args[:2], ["update", "--outdir"])
                self.assert_tmp_path(args[2], "freyja_update.")
                self.assertEqual(self.wd.read(outs[0]), "ARROW1\nstub-barcodes\n")
                self.assertEqual(self.wd.read(outs[1]), "lineages:\n  - B.1\n")
                self.assertEqual(json.loads(self.wd.read(outs[2])), {"B.1": "B.1"})
                self.assertEqual(self.wd.read(f"{db}/keep.txt"), "KEEP\n")
                self.assert_no_path(f"{db}/extra_unused.txt")
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs_and_keeps_unrelated(self):
        env, log = self._setup()
        env["STUB_FREYJA_FAIL"] = "1"
        outs = self._outs()
        for rel in outs:
            self.write(rel, "STALE\n")
        self.write("reference/freyja_db/keep.txt", "KEEP\n")
        self.assert_run_fails("freyja_update", env_extra=env)
        self.assert_outputs_absent(outs)
        self.assertEqual(self.wd.read("reference/freyja_db/keep.txt"), "KEEP\n")
        self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        for key, val in (
            ("STUB_FREYJA_UPDATE_OMIT", "usher_barcodes"),
            ("STUB_FREYJA_UPDATE_OMIT", "lineages.yml"),
            ("STUB_FREYJA_UPDATE_EMPTY", "lineages.yml"),
            ("STUB_FREYJA_UPDATE_CORRUPT_JSON", "1"),
        ):
            with self.subTest(key=key, val=val):
                self.reset()
                env, log = self._setup()
                env[key] = val
                outs = self._outs()
                for rel in outs:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("freyja_update", env_extra=env)
                self.assert_outputs_absent(outs)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_FREYJA_FAIL"] = "1"
        outs = self._outs()
        for rel in outs:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("freyja_update")
        mutated = self.remove_clear_line(shell, outs)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for rel in outs:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_corrupt_or_empty_update(self):
        for key, val in (("STUB_FREYJA_UPDATE_CORRUPT_JSON", "1"),
                         ("STUB_FREYJA_UPDATE_EMPTY", "lineages.yml")):
            with self.subTest(key=key, val=val):
                self.reset()
                env, log = self._setup()
                env[key] = val
                shell = self.expand_shell("freyja_update")
                mutated, removed = self.remove_guard_lines(shell, "freyja_update")
                self.assertGreaterEqual(removed, 4)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                outs = self._outs()
                if key == "STUB_FREYJA_UPDATE_CORRUPT_JSON":
                    self.assertEqual(self.wd.read(outs[2]), "not-json\n")
                else:
                    self.assertEqual(self.wd.path(outs[1]).stat().st_size, 0)
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# snpeff_ann
# ---------------------------------------------------------------------------

class SnpeffAnnTests(Phase3Base):
    OUTS = [
        "variants/ivar/snpeff/S1.snpeff.vcf.gz",
        "variants/ivar/snpeff/S1.snpeff.vcf.gz.tbi",
        "variants/ivar/snpeff/S1.snpeff.csv",
        "variants/ivar/snpeff/S1.snpeff.summary.html",
        "variants/ivar/snpeff/bcftools_stats/S1.snpeff.bcftools_stats.txt",
    ]

    def _setup(self):
        self.py_stub("snpEff", SNPEFF_ANN_STUB)
        self.py_stub("bgzip", BGZIP_STUB)
        self.py_stub("tabix", TABIX_STUB)
        self.py_stub("bcftools", BCFTOOLS_STATS_STUB)
        self.write_gz(
            "variants/ivar/S1.sorted.vcf.gz",
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t241\t.\tC\tT\t.\tPASS\t.\n")
        self.write("reference/genome.fa", ">chr1\nACGTACGT\n")
        self.write("reference/snpeff_db/genes.gff", "##gff\n")
        self.write("reference/snpeff.config", "genome : stub\n")
        return self.args_log("snpeff.log")

    def test_args_outputs_numeric_and_scratch(self):
        env, log = self._setup()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("snpeff_ann", env_extra=env)
        calls = read_calls(log)
        by = {c["tool"]: c for c in calls}
        self.assertEqual(set(by), {"snpEff", "bgzip", "tabix", "bcftools"})
        se = by["snpEff"]
        args = se["args"]
        self.assertEqual(args[0], "-Xmx1024m")
        self.assertEqual(args[1], "genome")
        self.assertEqual(args[2:4], ["-config", os.path.realpath(self.wd.root / "reference/snpeff.config")])
        self.assertEqual(args[4:6], ["-dataDir", os.path.realpath(self.wd.root / "reference/snpeff_db")])
        self.assertEqual(args[6], os.path.realpath(self.wd.root / "variants/ivar/S1.sorted.vcf.gz"))
        self.assertEqual(args[7], "-csvStats")
        self.assert_tmp_path(args[8], "snpeff_ann_S1", "S1.snpeff.csv")
        self.assertEqual(len(args), 9)
        cwd = Path(os.path.realpath(se["cwd"]))
        self.assertTrue(str(cwd).startswith(os.path.realpath(str(self.tmpdir)) + os.sep))
        self.assertTrue(cwd.name.startswith("snpeff_ann_S1."))
        bg = by["bgzip"]["args"]
        self.assertEqual(bg[:3], ["-c", "-@", "2"])
        self.assert_tmp_path(bg[3], "snpeff_ann_S1", "S1.snpeff.vcf")
        tb = by["tabix"]["args"]
        self.assertEqual(tb[:4], ["--threads", "2", "-p", "vcf"])
        self.assertEqual(tb[4], "-f")
        self.assert_tmp_path(tb[5], "snpeff_ann_S1", "S1.snpeff.vcf.gz")
        bc = by["bcftools"]["args"]
        self.assertEqual(bc[0], "stats")
        self.assert_tmp_path(bc[1], "snpeff_ann_S1", "S1.snpeff.vcf.gz")
        with gzip.open(self.wd.root / self.OUTS[0], "rt") as fh:
            vcf = fh.read()
        self.assertIn("##fileformat=VCFv4.2", vcf)
        self.assertIn("#CHROM\tPOS", vcf)
        self.assertIn("chr1\t241", vcf)
        self.assertEqual(self.wd.read(self.OUTS[1]), "TBI\n")
        self.assertIn("missense_variant (1)", self.wd.read(self.OUTS[2]))
        summary = self.wd.read(self.OUTS[3])
        self.assertNotIn("<html", summary.lower())
        self.assertIn("SnpEff: Variant analysis", summary)
        self.assertIn("<table", summary)
        self.assertIn("<td> 1 </td>", summary)
        self.assertIn("SN\t0\tnumber of records:\t4", self.wd.read(self.OUTS[4]))
        self.assert_no_path("snpEff_summary.html")
        self.assert_scratch_clean()

    def test_absolute_input_paths(self):
        env, log = self._setup()
        paths = {
            0: str(self.wd.root / "variants/ivar/S1.sorted.vcf.gz"),
            1: str(self.wd.root / "reference/genome.fa"),
            2: str(self.wd.root / "reference/snpeff_db"),
            3: str(self.wd.root / "reference/snpeff.config"),
        }
        self.assertTrue(all(os.path.exists(p) for p in paths.values()))
        self.assert_run_ok("snpeff_ann", input_override=paths, env_extra=env)
        args = read_calls(log)[0]["args"]
        self.assertEqual(args[2:4], ["-config", paths[3]])
        self.assertEqual(args[4:6], ["-dataDir", paths[2]])
        self.assertEqual(args[6], paths[0])
        self.assertEqual(self.wd.read(self.OUTS[1]), "TBI\n")
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_SNPEFF_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        proc, _, _ = self.assert_run_fails("snpeff_ann", env_extra=env)
        self.assertIn("snpEff failed", proc.stderr)
        self.assert_outputs_absent(self.OUTS)
        self.assert_scratch_clean()
        self.assert_no_path("snpEff_summary.html")

    def test_missing_and_corrupt_inputs_fail_closed(self):
        import shutil
        for case in ("vcf", "genome", "db", "config", "corrupt-vcf"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                if case == "vcf":
                    os.unlink(self.wd.root / "variants/ivar/S1.sorted.vcf.gz")
                elif case == "genome":
                    os.unlink(self.wd.root / "reference/genome.fa")
                elif case == "db":
                    shutil.rmtree(self.wd.root / "reference/snpeff_db")
                elif case == "config":
                    os.unlink(self.wd.root / "reference/snpeff.config")
                else:
                    self.write("variants/ivar/S1.sorted.vcf.gz", "not-gzip\n")
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("snpeff_ann", env_extra=env)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        cases = (
            ("STUB_SNPEFF_OMIT_VCF", "1"),
            ("STUB_SNPEFF_CORRUPT_VCF", "1"),
            ("STUB_SNPEFF_OMIT_SUMMARY", "1"),
            ("STUB_SNPEFF_EMPTY_SUMMARY", "1"),
            ("STUB_SNPEFF_BAD_SUMMARY", "1"),
            ("STUB_SNPEFF_NON_SNPEFF_HTML", "1"),
            ("STUB_SNPEFF_EMPTY_CSV", "1"),
            ("STUB_BGZIP_FAIL", "1"),
            ("STUB_TABIX_OMIT", "1"),
            ("STUB_BCFTOOLS_STATS_OMIT", "1"),
            ("STUB_BCFTOOLS_STATS_BAD_HEADER", "1"),
        )
        for key, val in cases:
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("snpeff_ann", env_extra=env)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()
                self.assert_no_path("snpEff_summary.html")

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("snpeff_ann", env_extra=env)
        for rel in self.OUTS:
            self.assertNotEqual(self.wd.path(rel).read_bytes(), b"STALE\n", rel)
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_SNPEFF_FAIL"] = "1"
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("snpeff_ann")
        mutated = self.remove_clear_line(shell, self.OUTS)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.OUTS:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_empty_summary(self):
        env, log = self._setup()
        env["STUB_SNPEFF_EMPTY_SUMMARY"] = "1"
        shell = self.expand_shell("snpeff_ann")
        mutated, removed = self.remove_guard_lines(shell, "snpeff_ann")
        self.assertGreaterEqual(removed, 15)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.path(self.OUTS[3]).stat().st_size, 0)
        self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# snpsift_extract
# ---------------------------------------------------------------------------

class SnpsiftExtractTests(Phase3Base):
    OUT = "variants/ivar/snpeff/S1.snpsift.txt"
    FIELDS = [
        "CHROM", "POS", "REF", "ALT",
        "ANN[*].GENE", "ANN[*].GENEID", "ANN[*].IMPACT", "ANN[*].EFFECT",
        "ANN[*].FEATURE", "ANN[*].FEATUREID", "ANN[*].BIOTYPE", "ANN[*].RANK",
        "ANN[*].HGVS_C", "ANN[*].HGVS_P", "ANN[*].CDNA_POS", "ANN[*].CDNA_LEN",
        "ANN[*].CDS_POS", "ANN[*].CDS_LEN", "ANN[*].AA_POS", "ANN[*].AA_LEN",
        "ANN[*].DISTANCE", "EFF[*].EFFECT", "EFF[*].FUNCLASS", "EFF[*].CODON",
        "EFF[*].AA", "EFF[*].AA_LEN",
    ]

    def _setup(self, records=True):
        self.py_stub("SnpSift", SNPSIFT_STUB)
        body = ("##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        if records:
            body += "chr1\t241\t.\tC\tT\t.\tPASS\tANN=T|missense_variant|MODERATE|S\n"
        self.write_gz("variants/ivar/snpeff/S1.snpeff.vcf.gz", body)
        return self.args_log("snpsift.log")

    def test_args_outputs_numeric_and_scratch(self):
        env, log = self._setup()
        for rel in (self.OUT,):
            self.write(rel, "STALE\n")
        self.assert_run_ok("snpsift_extract", env_extra=env)
        calls = read_calls(log)
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[:3], ["-Xmx1024m", "extractFields", "-s"])
        self.assertEqual(args[3:5], [",", "-e"])
        self.assertEqual(args[5], ".")
        self.assertEqual(args[6], "variants/ivar/snpeff/S1.snpeff.vcf.gz")
        self.assertEqual(args[7:], self.FIELDS)
        self.assertEqual(
            self.wd.read(self.OUT),
            "CHROM\tPOS\tREF\tALT\tANN[*].GENE\tANN[*].GENEID\tANN[*].IMPACT\n"
            "chr1\t241\tC\tT\tS\tgene-S\tMODERATE\n")
        self.assert_scratch_clean()

    def test_zero_variant_input_publishes_empty_table(self):
        env, log = self._setup(records=False)
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("snpsift_extract", env_extra=env)
        self.assertEqual(self.wd.read(self.OUT), "")
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_SNPSIFT_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        self.assert_run_fails("snpsift_extract", env_extra=env)
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_corrupt_and_bad_outputs_fail_closed(self):
        for key, val in (
            ("STUB_SNPSIFT_OMIT", "1"),
            ("STUB_SNPSIFT_EMPTY_FORCE", "1"),
            ("STUB_SNPSIFT_BAD_HEADER", "1"),
        ):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("snpsift_extract", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()
        for case in ("missing", "corrupt"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                p = self.wd.root / "variants/ivar/snpeff/S1.snpeff.vcf.gz"
                if case == "missing":
                    os.unlink(p)
                else:
                    p.write_text("not-gzip\n")
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("snpsift_extract", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_with_empty_or_rows(self):
        for records in (True, False):
            with self.subTest(records=records):
                self.reset()
                env, log = self._setup(records=records)
                self.write(self.OUT, "STALE\n")
                self.assert_run_ok("snpsift_extract", env_extra=env)
                self.assertNotEqual(self.wd.read(self.OUT), "STALE\n")
                if not records:
                    self.assertEqual(self.wd.read(self.OUT), "")
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_SNPSIFT_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        shell = self.expand_shell("snpsift_extract")
        mutated = self.remove_clear_line(shell, (self.OUT,))
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_bad_table(self):
        for key, expected in (("STUB_SNPSIFT_EMPTY_FORCE", ""),
                              ("STUB_SNPSIFT_BAD_HEADER", "BAD\tHEADER\nchr1\t241\n")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = "1"
                shell = self.expand_shell("snpsift_extract")
                mutated, removed = self.remove_guard_lines(shell, "snpsift_extract")
                self.assertGreaterEqual(removed, 3)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(self.wd.read(self.OUT), expected)
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# pangolin / pangolin_run_updated
# ---------------------------------------------------------------------------

class PangolinTests(Phase3Base):
    CELL = "variants/ivar/consensus/bcftools/S1.consensus.fa"
    OUT = "variants/ivar/consensus/bcftools/pangolin/S1.pangolin.csv"
    CASES = (
        ("pangolin", "test/fixtures/refs/pangolin_db", None),
        ("pangolin_run_updated", "reference/pangolin_db", {"pango_database": ""}),
    )

    def _setup(self, rule, db, config):
        self.py_stub("pangolin", PANGOLIN_STUB)
        self.write(self.CELL, ">S1\nACGTACGT\n")
        (self.wd.root / db).mkdir(parents=True, exist_ok=True)
        return self.args_log(f"{rule}.log")

    def test_args_outputs_numeric_and_xdg_scratch(self):
        for rule, db, config in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, db, config)
                self.write(self.OUT, "STALE\n")
                self.assert_run_ok(rule, config=config, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                call = calls[0]
                args = call["args"]
                self.assertEqual(args[0], self.CELL)
                self.assertEqual(args[1:3], ["--datadir", db])
                self.assertEqual(args[3], "--outfile")
                self.assert_tmp_path(args[4], rule + "_S1", "S1.pangolin.csv")
                self.assertEqual(args[5:], ["--threads", "2"])
                self.assertEqual(len(args), 7)
                xdg = call["XDG_CACHE_HOME"]
                self.assertTrue(xdg.startswith(str(self.tmpdir) + os.sep), xdg)
                p = Path(xdg)
                self.assertEqual(p.name, "xdg_cache")
                self.assertTrue(p.parent.name.startswith(rule + "_S1."))
                self.assertEqual(
                    self.wd.read(self.OUT),
                    "taxon,lineage,conflict,notes\nS1,B.1.617.2,0.99,stub\n")
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for rule, db, config in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, db, config)
                env["STUB_PANGOLIN_FAIL"] = "1"
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails(rule, config=config, env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_missing_and_bad_inputs_fail_closed(self):
        import shutil
        for rule, db, config in self.CASES:
            for case in ("missing-fasta", "bad-fasta", "missing-db"):
                with self.subTest(rule=rule, case=case):
                    self.reset()
                    env, log = self._setup(rule, db, config)
                    if case == "missing-fasta":
                        os.unlink(self.wd.root / self.CELL)
                    elif case == "bad-fasta":
                        self.write(self.CELL, "ACGT\n")
                    else:
                        shutil.rmtree(self.wd.root / db)
                    self.write(self.OUT, "STALE\n")
                    self.assert_run_fails(rule, config=config, env_extra=env)
                    self.assert_no_path(self.OUT)
                    self.assert_scratch_clean()

    def test_missing_empty_and_bad_header_outputs_fail_closed(self):
        for rule, db, config in self.CASES:
            for key, val in (("STUB_PANGOLIN_OMIT", "1"),
                             ("STUB_PANGOLIN_EMPTY", "1"),
                             ("STUB_PANGOLIN_BAD_HEADER", "1")):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, db, config)
                    env[key] = val
                    self.write(self.OUT, "STALE\n")
                    self.assert_run_fails(rule, config=config, env_extra=env)
                    self.assert_no_path(self.OUT)
                    self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        for rule, db, config in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, db, config)
                self.write(self.OUT, "STALE\n")
                self.assert_run_ok(rule, config=config, env_extra=env)
                self.assertIn("S1,B.1.617.2", self.wd.read(self.OUT))
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, db, config in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule, db, config)
                env["STUB_PANGOLIN_FAIL"] = "1"
                self.write(self.OUT, "STALE\n")
                shell = self.expand_shell(rule, config=config)
                mutated = self.remove_clear_line(shell, (self.OUT,))
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                self.assertEqual(self.wd.read(self.OUT), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_bad_header(self):
        for rule, db, config in self.CASES:
            for key, expected in (("STUB_PANGOLIN_EMPTY", ""),
                                  ("STUB_PANGOLIN_BAD_HEADER", "other,columns\nS1,B.1\n")):
                with self.subTest(rule=rule, key=key):
                    self.reset()
                    env, log = self._setup(rule, db, config)
                    env[key] = "1"
                    shell = self.expand_shell(rule, config=config)
                    mutated, removed = self.remove_guard_lines(shell, rule)
                    self.assertGreaterEqual(removed, 5)
                    proc = self.run_custom_shell(mutated, env)
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    self.assertEqual(self.wd.read(self.OUT), expected)
                    self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# nextclade
# ---------------------------------------------------------------------------

class NextcladeTests(Phase3Base):
    CELL = "variants/ivar/consensus/bcftools/S1.consensus.fa"
    OUT = "variants/ivar/consensus/bcftools/nextclade/S1.csv"

    def _setup(self):
        self.py_stub("nextclade", NEXTCLADE_STUB)
        self.write(self.CELL, ">S1\nACGTACGT\n")
        self.write("reference/nextclade_db/versions.json", "{}\n")
        return self.args_log("nextclade.log")

    def test_args_outputs_numeric_and_extra_outputs_discarded(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("nextclade", env_extra=env)
        calls = read_calls(log)
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[:4], ["run", "--jobs", "2", "--input-dataset"])
        self.assertEqual(args[4], "reference/nextclade_db")
        self.assertEqual(args[5], "--output-all")
        outdir = args[6]
        self.assertTrue(outdir.endswith("/"))
        p = Path(outdir.rstrip("/"))
        self.assertTrue(str(p).startswith(str(self.tmpdir) + os.sep), outdir)
        self.assertTrue(p.name.startswith("nextclade_S1."))
        self.assertEqual(args[7:], ["--output-basename", "S1", self.CELL])
        self.assertEqual(
            self.wd.read(self.OUT),
            "seqName;clade;qc.overallScore\nS1;20I;0.99\n")
        out_parent = self.wd.root / "variants/ivar/consensus/bcftools/nextclade"
        self.assertEqual([x.name for x in out_parent.iterdir()], ["S1.csv"])
        self.assert_scratch_clean()

    def test_absolute_input_paths(self):
        env, log = self._setup()
        paths = {
            0: str(self.wd.root / self.CELL),
            1: str(self.wd.root / "reference/nextclade_db"),
        }
        self.assert_run_ok("nextclade", input_override=paths, env_extra=env)
        args = read_calls(log)[0]["args"]
        self.assertEqual(args[4], paths[1])
        self.assertEqual(args[-1], paths[0])
        self.assertIn("S1;20I", self.wd.read(self.OUT))
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_NEXTCLADE_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        self.assert_run_fails("nextclade", env_extra=env)
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_and_bad_inputs_fail_closed(self):
        import shutil
        for case in ("missing-fasta", "bad-fasta", "missing-db"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                if case == "missing-fasta":
                    os.unlink(self.wd.root / self.CELL)
                elif case == "bad-fasta":
                    self.write(self.CELL, "ACGT\n")
                else:
                    shutil.rmtree(self.wd.root / "reference/nextclade_db")
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("nextclade", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_missing_empty_and_bad_header_outputs_fail_closed(self):
        for key, val in (("STUB_NEXTCLADE_OMIT", "1"),
                         ("STUB_NEXTCLADE_EMPTY", "1"),
                         ("STUB_NEXTCLADE_BAD_HEADER", "1")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("nextclade", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("nextclade", env_extra=env)
        self.assertIn("S1;20I", self.wd.read(self.OUT))
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_NEXTCLADE_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        shell = self.expand_shell("nextclade")
        mutated = self.remove_clear_line(shell, (self.OUT,))
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_bad_header(self):
        for key, expected in (("STUB_NEXTCLADE_EMPTY", ""),
                              ("STUB_NEXTCLADE_BAD_HEADER", "foo;bar\n1;2\n")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = "1"
                shell = self.expand_shell("nextclade")
                mutated, removed = self.remove_guard_lines(shell, "nextclade")
                self.assertGreaterEqual(removed, 6)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(self.wd.read(self.OUT), expected)
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# assemble_spades / assemble_unicycler / assemble_minia
# ---------------------------------------------------------------------------

class AssemblerTests(Phase3Base):
    INPUTS = ("assembly/cutadapt/S1_1.trim.fastq.gz",
              "assembly/cutadapt/S1_2.trim.fastq.gz")
    CASES = {
        "assemble_spades": [
            "assembly/spades/rnaviral/S1.scaffolds.fa.gz",
            "assembly/spades/rnaviral/S1.contigs.fa.gz",
            "assembly/spades/rnaviral/S1.assembly.gfa.gz",
            "assembly/spades/rnaviral/S1.spades.log",
        ],
        "assemble_unicycler": [
            "assembly/unicycler/S1.scaffolds.fa.gz",
            "assembly/unicycler/S1.assembly.gfa.gz",
            "assembly/unicycler/S1.unicycler.log",
        ],
        "assemble_minia": [
            "assembly/minia/S1.contigs.fa",
            "assembly/minia/S1.unitigs.fa",
            "assembly/minia/S1.h5",
        ],
    }
    FAIL_KEY = {
        "assemble_spades": "STUB_SPADES_FAIL",
        "assemble_unicycler": "STUB_UNICYCLER_FAIL",
        "assemble_minia": "STUB_MINIA_FAIL",
    }

    def _setup(self, rule):
        if rule == "assemble_spades":
            self.py_stub("spades.py", SPADES_STUB)
        elif rule == "assemble_unicycler":
            self.py_stub("unicycler", UNICYCLER_STUB)
        else:
            self.py_stub("minia", MINIA_STUB)
        for rel in self.INPUTS:
            self.write_gz(rel, make_fastq(4))
        return self.args_log(f"{rule}.log")

    def test_args_outputs_numeric_and_scratch(self):
        for rule, outs in self.CASES.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                for rel in outs:
                    self.write(rel, "STALE\n")
                self.assert_run_ok(rule, env_extra=env)
                calls = read_calls(log)
                self.assertEqual(len(calls), 1)
                call = calls[0]
                args = call["args"]
                cwd = Path(os.path.realpath(call["cwd"]))
                self.assertTrue(str(cwd).startswith(os.path.realpath(str(self.tmpdir)) + os.sep))
                self.assertTrue(cwd.name.startswith(rule + "_S1."))
                if rule == "assemble_spades":
                    self.assertEqual(
                        args,
                        ["--rnaviral", "--threads", "2", "--memory", "1",
                         "-1", os.path.realpath(self.wd.root / self.INPUTS[0]),
                         "-2", os.path.realpath(self.wd.root / self.INPUTS[1]),
                         "-o", "./"])
                    self.assertIn("SPAdes log threads=2 memory=1",
                                  self.wd.read(outs[3]))
                    with gzip.open(self.wd.root / outs[0], "rt") as fh:
                        self.assertTrue(fh.read().startswith(">NODE_1"))
                    with gzip.open(self.wd.root / outs[1], "rt") as fh:
                        self.assertTrue(fh.read().startswith(">NODE_1"))
                    with gzip.open(self.wd.root / outs[2], "rt") as fh:
                        self.assertTrue(fh.read().startswith("H\tVN:Z:1.0"))
                    # spades_mode gate honored
                    self.assert_run_ok(rule, config={"spades_mode": "isolate"},
                                       env_extra=env)
                    second = read_calls(log)[-1]
                    self.assertEqual(second["args"][0], "--isolate")
                elif rule == "assemble_unicycler":
                    self.assertEqual(
                        args,
                        ["--threads", "2",
                         "-1", os.path.realpath(self.wd.root / self.INPUTS[0]),
                         "-2", os.path.realpath(self.wd.root / self.INPUTS[1]),
                         "--out", "./"])
                    self.assertIn("Unicycler log threads=2",
                                  self.wd.read(outs[2]))
                    with gzip.open(self.wd.root / outs[0], "rt") as fh:
                        self.assertTrue(fh.read().startswith(">CONTIG_1"))
                    with gzip.open(self.wd.root / outs[1], "rt") as fh:
                        self.assertTrue(fh.read().startswith("H\tVN:Z:1.0"))
                else:
                    self.assertEqual(
                        args,
                        ["-kmer-size", "31", "-abundance-min", "20",
                         "-nb-cores", "2", "-in", "S1.input_files.txt",
                         "-out", "S1"])
                    self.assertTrue(self.wd.read(outs[0]).startswith(">contig_1"))
                    self.assertTrue(self.wd.read(outs[1]).startswith(">unitig_1"))
                    self.assertEqual(
                        self.wd.path(outs[2]).read_bytes()[:8],
                        b"\x89HDF\r\n\x1a\n")
                self.assert_no_path(".tmp")
                self.assert_scratch_clean()

    def test_absolute_input_paths(self):
        for rule, outs in self.CASES.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                paths = {i: str(self.wd.root / rel)
                         for i, rel in enumerate(self.INPUTS)}
                self.assert_run_ok(rule, input_override=paths, env_extra=env)
                args = read_calls(log)[0]["args"]
                if rule == "assemble_spades":
                    self.assertEqual(args[6], paths[0])
                    self.assertEqual(args[8], paths[1])
                elif rule == "assemble_unicycler":
                    self.assertEqual(args[3], paths[0])
                    self.assertEqual(args[5], paths[1])
                else:
                    # minia reads the list from scratch; the stub checks both
                    # listed inputs are readable, so reaching publish proves
                    # the absolute paths were written correctly.
                    self.assertEqual(args[6:8], ["-in", "S1.input_files.txt"])
                for rel in outs:
                    self.assertTrue(self.wd.exists(rel), rel)
                self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for rule, outs in self.CASES.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                env[self.FAIL_KEY[rule]] = "1"
                for rel in outs:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_outputs_absent(outs)
                self.assert_no_path(".tmp")
                self.assert_scratch_clean()

    def test_missing_and_empty_inputs_fail_closed(self):
        for rule, outs in self.CASES.items():
            for case in ("missing", "empty"):
                with self.subTest(rule=rule, case=case):
                    self.reset()
                    env, log = self._setup(rule)
                    if case == "missing":
                        os.unlink(self.wd.root / self.INPUTS[0])
                    else:
                        self.write(self.INPUTS[0], "")
                    for rel in outs:
                        self.write(rel, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_outputs_absent(outs)
                    self.assert_scratch_clean()

    def test_missing_empty_and_corrupt_outputs_fail_closed(self):
        cases = {
            "assemble_spades": (
                ("STUB_SPADES_OMIT", "spades.log"),
                ("STUB_SPADES_EMPTY_LOG", "1"),
                ("STUB_SPADES_CORRUPT", "scaffolds"),
                ("STUB_SPADES_CORRUPT", "contigs"),
                ("STUB_SPADES_CORRUPT", "gfa"),
            ),
            "assemble_unicycler": (
                ("STUB_UNICYCLER_OMIT", "unicycler.log"),
                ("STUB_UNICYCLER_EMPTY_LOG", "1"),
                ("STUB_UNICYCLER_CORRUPT", "fasta"),
                ("STUB_UNICYCLER_CORRUPT", "gfa"),
            ),
            "assemble_minia": (
                ("STUB_MINIA_OMIT", ".unitigs.fa"),
                ("STUB_MINIA_OMIT", ".h5"),
                ("STUB_MINIA_CORRUPT", "unitigs"),
                ("STUB_MINIA_CORRUPT", "contigs"),
                ("STUB_MINIA_CORRUPT", "h5"),
                ("STUB_MINIA_EMPTY", ".h5"),
            ),
        }
        for rule, rule_cases in cases.items():
            outs = self.CASES[rule]
            for key, val in rule_cases:
                with self.subTest(rule=rule, key=key, val=val):
                    self.reset()
                    env, log = self._setup(rule)
                    env[key] = val
                    for rel in outs:
                        self.write(rel, "STALE\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_outputs_absent(outs)
                    self.assert_scratch_clean()

    def test_legitimate_empty_assembly_and_contig_edges(self):
        with self.subTest(case="spades no assemblies"):
            env, log = self._setup("assemble_spades")
            env["STUB_SPADES_NO_ASSEMBLY"] = "1"
            self.assert_run_ok("assemble_spades", env_extra=env)
            outs = self.CASES["assemble_spades"]
            for rel in outs[:3]:
                with gzip.open(self.wd.root / rel, "rt") as fh:
                    self.assertEqual(fh.read(), "")
            self.assertTrue(self.wd.read(outs[3]))
            self.assert_scratch_clean()
        with self.subTest(case="unicycler no assemblies"):
            self.reset()
            env, log = self._setup("assemble_unicycler")
            env["STUB_UNICYCLER_NO_ASSEMBLY"] = "1"
            self.assert_run_ok("assemble_unicycler", env_extra=env)
            outs = self.CASES["assemble_unicycler"]
            for rel in outs[:2]:
                with gzip.open(self.wd.root / rel, "rt") as fh:
                    self.assertEqual(fh.read(), "")
            self.assertTrue(self.wd.read(outs[2]))
            self.assert_scratch_clean()
        with self.subTest(case="minia missing contigs"):
            self.reset()
            env, log = self._setup("assemble_minia")
            env["STUB_MINIA_NO_CONTIGS"] = "1"
            self.assert_run_ok("assemble_minia", env_extra=env)
            outs = self.CASES["assemble_minia"]
            self.assertEqual(self.wd.read(outs[0]), "")
            self.assertTrue(self.wd.read(outs[1]).startswith(">unitig_1"))
            self.assert_scratch_clean()
        with self.subTest(case="minia empty unitigs"):
            self.reset()
            env, log = self._setup("assemble_minia")
            env["STUB_MINIA_EMPTY"] = ".unitigs.fa"
            self.assert_run_ok("assemble_minia", env_extra=env)
            outs = self.CASES["assemble_minia"]
            self.assertEqual(self.wd.read(outs[1]), "")
            self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        for rule, outs in self.CASES.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                for rel in outs:
                    self.write(rel, "STALE\n")
                self.assert_run_ok(rule, env_extra=env)
                for rel in outs:
                    self.assertNotEqual(self.wd.path(rel).read_bytes(), b"STALE\n", rel)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, outs in self.CASES.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                env[self.FAIL_KEY[rule]] = "1"
                for rel in outs:
                    self.write(rel, "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(shell, outs)
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                for rel in outs:
                    self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_corrupt_assembly(self):
        cases = {
            "assemble_spades": ("STUB_SPADES_CORRUPT", "scaffolds",
                                "scaffolds.fa.gz", "not fasta"),
            "assemble_unicycler": ("STUB_UNICYCLER_CORRUPT", "fasta",
                                   "scaffolds.fa.gz", "not fasta"),
            "assemble_minia": ("STUB_MINIA_CORRUPT", "h5", ".h5", None),
        }
        for rule, (env_key, env_val, suffix, text) in cases.items():
            with self.subTest(rule=rule):
                self.reset()
                env, log = self._setup(rule)
                env[env_key] = env_val
                shell = self.expand_shell(rule)
                mutated, removed = self.remove_guard_lines(shell, rule)
                self.assertGreaterEqual(removed, 5)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                target = next(r for r in self.CASES[rule] if r.endswith(suffix))
                if rule == "assemble_minia":
                    self.assertEqual(self.wd.path(target).read_bytes(),
                                     b"not an hdf5 file\n")
                else:
                    with gzip.open(self.wd.root / target, "rt") as fh:
                        self.assertTrue(fh.read().startswith(text))
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# barcode_qc_manifest
# ---------------------------------------------------------------------------

class BarcodeQcManifestTests(Phase3Base):
    OUTS = [
        "qc/fail_barcodes_no_sample_mqc.tsv",
        "qc/fail_no_barcode_samples_mqc.tsv",
        "qc/fail_barcode_count_samples_mqc.tsv",
    ]
    HEADERS = [
        "Barcode\tRead count\n",
        "Sample\tMissing barcode\n",
        "Sample\tBarcode count\n",
    ]

    def _custom(self):
        self.write_gz("bc_fastq/barcode1/reads.fastq.gz", make_fastq(5))
        self.write_gz("bc_fastq/barcode2/reads.fastq.gz", make_fastq(4))
        self.write_gz("bc_fastq/barcode3/reads.fastq.gz", make_fastq(5))
        self.write_gz("bc_fastq/barcode4/reads.fastq.gz", make_fastq(3))
        self.write("bc_fastq/barcode5/reads.fastq", make_fastq(4))
        self.write("bc_fastq/barcode6/reads.fastq", make_fastq(6))
        self.write("bc_meta.tsv",
                   "sample\tbarcode\nS1\tbarcode1\nS2\tbarcode2\nS3\tbarcode9\n")
        return {"fastq_dir": "bc_fastq", "metadata_file": "bc_meta.tsv",
                "min_barcode_reads": 5}

    def test_threshold_semantics_and_numeric_tables(self):
        cfg = self._custom()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("barcode_qc_manifest", config=cfg)
        self.assertEqual(
            self.wd.read(self.OUTS[0]),
            "Barcode\tRead count\nbarcode3\t5\nbarcode6\t6\n")
        self.assertEqual(self.wd.read(self.OUTS[1]),
                         "Sample\tMissing barcode\nS3\tbarcode9\n")
        self.assertEqual(self.wd.read(self.OUTS[2]),
                         "Sample\tBarcode count\nS2\t4\n")
        self.assertFalse(self.wd.exists(
            "qc/fail_guppyplex_count_samples_mqc.tsv"),
            "guppyplex fail table must not be a placeholder from barcode_qc_manifest")
        self.assert_scratch_clean()

    def test_healthy_input_produces_header_only_tables(self):
        self.write_gz("healthy_fastq/barcode1/reads.fastq.gz", make_fastq(5))
        self.write("healthy_meta.tsv", "sample\tbarcode\nS1\tbarcode1\n")
        cfg = {"fastq_dir": "healthy_fastq", "metadata_file": "healthy_meta.tsv",
               "min_barcode_reads": 5}
        self.assert_run_ok("barcode_qc_manifest", config=cfg)
        for rel, header in zip(self.OUTS, self.HEADERS):
            self.assertEqual(self.wd.read(rel), header)
            self.assertTrue(self.wd.exists(rel))
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        for case in ("missing-dir", "missing-meta", "header-only-meta",
                     "missing-barcode", "corrupt-gz"):
            with self.subTest(case=case):
                self.reset()
                cfg = self._custom()
                if case == "missing-dir":
                    cfg["fastq_dir"] = "no_such_dir"
                elif case == "missing-meta":
                    cfg["metadata_file"] = "no_such_meta.tsv"
                elif case == "header-only-meta":
                    self.write("bc_meta.tsv", "sample\tbarcode\n")
                elif case == "missing-barcode":
                    self.write("bc_meta.tsv", "sample\tbarcode\nS4\n")
                else:
                    self.write("bc_fastq/barcode1/reads.fastq.gz", "not-gzip\n")
                for rel in self.OUTS:
                    self.write(rel, "STALE\n")
                self.assert_run_fails("barcode_qc_manifest", config=cfg)
                self.assert_outputs_absent(self.OUTS)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        cfg = self._custom()
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        self.assert_run_ok("barcode_qc_manifest", config=cfg)
        self.assertIn("barcode3\t5", self.wd.read(self.OUTS[0]))
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        cfg = self._custom()
        self.write("bc_fastq/barcode1/reads.fastq.gz", "not-gzip\n")
        for rel in self.OUTS:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("barcode_qc_manifest", config=cfg)
        mutated = self.remove_clear_line(shell, self.OUTS)
        proc = self.run_custom_shell(mutated)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.OUTS:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_missing_fastq_dir(self):
        self.write("bc_meta.tsv", "sample\tbarcode\n")
        cfg = {"fastq_dir": "no_such_dir", "metadata_file": "bc_meta.tsv",
               "min_barcode_reads": 5}
        shell = self.expand_shell("barcode_qc_manifest", config=cfg)
        mutated, removed = self.remove_guard_lines(shell, "barcode_qc_manifest")
        self.assertGreaterEqual(removed, 10)
        proc = self.run_custom_shell(mutated)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        for rel, header in zip(self.OUTS, self.HEADERS):
            self.assertEqual(self.wd.read(rel), header)
        self.assert_scratch_clean()

    def test_unassigned_threshold_ge_mutation_drops_equal_count(self):
        cfg = self._custom()
        shell = self.expand_shell("barcode_qc_manifest", config=cfg)
        old = 'if [ "$count" -ge 5 ]; then'
        self.assertIn(old, shell)
        mutated = shell.replace(old, 'if [ "$count" -gt 5 ]; then', 1)
        self.assertNotEqual(mutated, shell)
        proc = self.run_custom_shell(mutated)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        table = self.wd.read(self.OUTS[0])
        self.assertNotIn("barcode3\t5", table)
        self.assertIn("barcode6\t6", table)
        self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# pycoqc
# ---------------------------------------------------------------------------

class PycoqcTests(Phase3Base):
    SUMMARY = "nanopore/S1.sequencing_summary.txt"
    OUT = "pycoqc/pycoqc.json"
    HTML = "pycoqc/pycoqc.html"
    BOTH = (OUT, HTML)

    def _setup(self):
        self.py_stub("pycoqc", PYCOQC_STUB)
        self.write(self.SUMMARY,
                   "read_id\tsequence_length_template\n"
                   "r1\t100\nr2\t200\nr3\t300\n")
        env, log = self.args_log("pycoqc.log")
        return env, log

    def test_args_outputs_numeric_and_upstream_cli_flags(self):
        env, log = self._setup()
        cfg = {"sequencing_summary": self.SUMMARY}
        self.assert_run_ok("pycoqc", config=cfg, env_extra=env)
        calls = read_calls(log)
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(len(args), 6)
        self.assertIn("--summary_file", args)
        self.assertEqual(args[args.index("--summary_file") + 1], self.SUMMARY)
        self.assertIn("--json_outfile", args)
        json_tmp = args[args.index("--json_outfile") + 1]
        self.assertIn("--html_outfile", args)
        html_tmp = args[args.index("--html_outfile") + 1]
        self.assert_tmp_path(json_tmp, "pycoqc.", "pycoqc.json")
        self.assert_tmp_path(html_tmp, "pycoqc.", "pycoqc.html")
        data = json.loads(self.wd.read(self.OUT))
        self.assertEqual(data["summary"]["total_reads"], 3)
        self.assertIn("<html", self.wd.read(self.HTML))
        self.assert_scratch_clean()
        shell = self.expand_shell("pycoqc", config=cfg)
        code = "\n".join(line for line in shell.splitlines()
                         if not line.lstrip().startswith("#"))
        self.assertNotIn("--json_output", code)
        self.assertIn("--json_outfile", code)
        self.assertIn("--html_outfile", code)

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_PYCOQC_FAIL"] = "1"
        for rel in self.BOTH:
            self.write(rel, "STALE\n")
        self.assert_run_fails("pycoqc",
                              config={"sequencing_summary": self.SUMMARY},
                              env_extra=env)
        for rel in self.BOTH:
            self.assert_no_path(rel)
        self.assert_scratch_clean()

    def test_missing_and_corrupt_outputs_fail_closed(self):
        for key, val in (
            ("STUB_PYCOQC_OMIT", "1"),
            ("STUB_PYCOQC_OMIT_HTML", "1"),
            ("STUB_PYCOQC_BAD_HTML", "1"),
            ("STUB_PYCOQC_EMPTY", "1"),
            ("STUB_PYCOQC_CORRUPT", "1"),
            ("STUB_PYCOQC_EMPTY_OBJECT", "1"),
        ):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                for rel in self.BOTH:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(
                    "pycoqc", config={"sequencing_summary": self.SUMMARY},
                    env_extra=env)
                for rel in self.BOTH:
                    self.assert_no_path(rel)
                self.assert_scratch_clean()

    def test_missing_and_empty_summary_fail_closed(self):
        for case in ("missing", "empty"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                if case == "missing":
                    os.unlink(self.wd.root / self.SUMMARY)
                else:
                    self.write(self.SUMMARY, "")
                for rel in self.BOTH:
                    self.write(rel, "STALE\n")
                self.assert_run_fails(
                    "pycoqc", config={"sequencing_summary": self.SUMMARY},
                    env_extra=env)
                for rel in self.BOTH:
                    self.assert_no_path(rel)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        for rel in self.BOTH:
            self.write(rel, "STALE\n")
        self.assert_run_ok("pycoqc", config={"sequencing_summary": self.SUMMARY},
                           env_extra=env)
        self.assertEqual(json.loads(self.wd.read(self.OUT))["summary"]["total_reads"], 3)
        self.assertIn("<html", self.wd.read(self.HTML))
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_PYCOQC_FAIL"] = "1"
        for rel in self.BOTH:
            self.write(rel, "STALE\n")
        shell = self.expand_shell("pycoqc", config={"sequencing_summary": self.SUMMARY})
        mutated = self.remove_clear_line(shell, self.BOTH)
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for rel in self.BOTH:
            self.assertEqual(self.wd.read(rel), "STALE\n")

    def test_output_guard_mutation_accepts_corrupt_json(self):
        env, log = self._setup()
        env["STUB_PYCOQC_CORRUPT"] = "1"
        shell = self.expand_shell("pycoqc", config={"sequencing_summary": self.SUMMARY})
        mutated, removed = self.remove_guard_lines(shell, "pycoqc")
        self.assertGreaterEqual(removed, 3)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.read(self.OUT), "not-json\n")
        self.assertIn("<html", self.wd.read(self.HTML))
        self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# nanoplot
# ---------------------------------------------------------------------------

class NanoplotTests(Phase3Base):
    INPUT = "fastq/S1.fastq.gz"
    OUT = "nanoplot/S1/NanoStats.txt"

    def _setup(self):
        self.py_stub("NanoPlot", NANOPLOT_STUB)
        self.write_gz(self.INPUT,
                      "@a\nACGT\n+\nIIII\n@b\nACGTAC\n+\nIIIIII\n")
        return self.args_log("nanoplot.log")

    def test_args_outputs_numeric_and_upstream_cli_flags(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("nanoplot", env_extra=env)
        calls = read_calls(log)
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[:2], ["--fastq", self.INPUT])
        self.assertEqual(args[2], "--outdir")
        self.assert_tmp_path(args[3], "nanoplot_S1.")
        self.assertEqual(args[4:], ["--threads", "2"])
        self.assertEqual(len(args), 6)
        stats = self.wd.read(self.OUT)
        self.assertIn("Mean read length:    5.0", stats)
        self.assertIn("Number of reads:     2.0", stats)
        out_parent = self.wd.root / "nanoplot/S1"
        self.assertEqual([x.name for x in out_parent.iterdir()], ["NanoStats.txt"])
        self.assert_scratch_clean()
        shell = self.expand_shell("nanoplot")
        code = "\n".join(line for line in shell.splitlines()
                         if not line.lstrip().startswith("#"))
        for bad in ("--N ", "--drop-outs", "--maxlength", "--tsv_stats"):
            self.assertNotIn(bad, code)

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_NANOPLOT_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        self.assert_run_fails("nanoplot", env_extra=env)
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_and_corrupt_inputs_fail_closed(self):
        for case in ("missing", "empty", "corrupt"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                p = self.wd.root / self.INPUT
                if case == "missing":
                    os.unlink(p)
                elif case == "empty":
                    self.write_gz(self.INPUT, "")
                else:
                    p.write_text("not-gzip\n")
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("nanoplot", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_missing_empty_and_bad_stats_fail_closed(self):
        for key, val in (("STUB_NANOPLOT_OMIT", "1"),
                         ("STUB_NANOPLOT_EMPTY", "1"),
                         ("STUB_NANOPLOT_BAD", "1")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("nanoplot", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("nanoplot", env_extra=env)
        self.assertIn("Mean read length:    5.0", self.wd.read(self.OUT))
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_NANOPLOT_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        shell = self.expand_shell("nanoplot")
        mutated = self.remove_clear_line(shell, (self.OUT,))
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")

    def test_output_guard_mutation_accepts_bad_stats(self):
        env, log = self._setup()
        env["STUB_NANOPLOT_BAD"] = "1"
        shell = self.expand_shell("nanoplot")
        mutated, removed = self.remove_guard_lines(shell, "nanoplot")
        self.assertGreaterEqual(removed, 4)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(self.wd.read(self.OUT), "bad stats\n")
        self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# bcftools_stats_nanopore
# ---------------------------------------------------------------------------

class BcftoolsStatsNanoporeTests(Phase3Base):
    INPUT = "variants/ivar/S1.sorted.vcf.gz"
    OUT = "variants/bcftools_stats/S1.bcftools.stats.txt"

    def _setup(self):
        self.py_stub("bcftools", BCFTOOLS_STATS_STUB)
        self.write_gz(
            self.INPUT,
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr1\t241\t.\tC\tT\t.\tPASS\t.\n")
        return self.args_log("bcftools_stats.log")

    def test_args_outputs_numeric_and_scratch(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("bcftools_stats_nanopore", env_extra=env)
        calls = read_calls(log)
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["args"], ["stats", self.INPUT])
        self.assertEqual(self.wd.read(self.OUT),
                         "# This file was produced by bcftools stats\n"
                         "SN\t0\tnumber of records:\t4\n"
                         "TSTV\t0\t4\t2\t2\t4\t0\n")
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_STATS_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        self.assert_run_fails("bcftools_stats_nanopore", env_extra=env)
        self.assert_no_path(self.OUT)
        self.assert_scratch_clean()

    def test_missing_corrupt_and_bad_outputs_fail_closed(self):
        for case in ("missing", "corrupt"):
            with self.subTest(case=case):
                self.reset()
                env, log = self._setup()
                p = self.wd.root / self.INPUT
                if case == "missing":
                    os.unlink(p)
                else:
                    p.write_text("not-gzip\n")
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("bcftools_stats_nanopore", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()
        for key, val in (("STUB_BCFTOOLS_STATS_OMIT", "1"),
                         ("STUB_BCFTOOLS_STATS_BAD_HEADER", "1")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = val
                self.write(self.OUT, "STALE\n")
                self.assert_run_fails("bcftools_stats_nanopore", env_extra=env)
                self.assert_no_path(self.OUT)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        env, log = self._setup()
        self.write(self.OUT, "STALE\n")
        self.assert_run_ok("bcftools_stats_nanopore", env_extra=env)
        self.assertIn("SN\t0", self.wd.read(self.OUT))
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        env, log = self._setup()
        env["STUB_BCFTOOLS_STATS_FAIL"] = "1"
        self.write(self.OUT, "STALE\n")
        shell = self.expand_shell("bcftools_stats_nanopore")
        mutated = self.remove_clear_line(shell, (self.OUT,))
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read(self.OUT), "STALE\n")

    def test_output_guard_mutation_accepts_empty_or_bad_stats(self):
        for key, expected in (("STUB_BCFTOOLS_STATS_OMIT", ""),
                              ("STUB_BCFTOOLS_STATS_BAD_HEADER",
                               "not bcftools stats\n")):
            with self.subTest(key=key):
                self.reset()
                env, log = self._setup()
                env[key] = "1"
                shell = self.expand_shell("bcftools_stats_nanopore")
                mutated, removed = self.remove_guard_lines(shell, "bcftools_stats_nanopore")
                self.assertGreaterEqual(removed, 3)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(self.wd.read(self.OUT), expected)
                self.assert_scratch_clean()


if __name__ == "__main__":
    import unittest
    unittest.main()
