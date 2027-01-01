"""Executed shell tests for gated reference-prep, indexing and clade rules.

Covers the ten previously unreferenced when-gated rules (gunzip_*,
untar_kraken2_db, kraken2_build, get_primer_fasta, build_bowtie2_index,
mosdepth_genome_wgs, pangolin_updatedata, nextclade_clade_mqc) with the exact
production shells from main.oxoflow, deterministic fixtures/stubs, failure
injection and stale-output/rerun guards. Real-engine when-gate coverage lives
in check_engine_runs.py; plan coverage in check_plans.sh.
"""

import gzip
import io
import json
import os
import shlex
import shutil
import subprocess
import sys
import tarfile

from rule_test_base import RuleShellTestBase, PY


GREP_SHIM = r"""
import os, re, sys
REAL = {real!r}
args = sys.argv[1:]
if "-o" in args and "-P" in args:
    rx = re.compile(args[-1])
    out = []
    for line in sys.stdin.read().splitlines():
        m = rx.search(line)
        if m:
            out.append(m.group(0))
    if out:
        sys.stdout.write("\n".join(out) + "\n")
        sys.exit(0)
    sys.exit(1)
os.execv(REAL, [REAL] + args)
"""

TAR_SHIM = r"""
import os, sys
REAL = {real!r}
args = sys.argv[1:]
norm = []
for a in args:
    if a.startswith("-") and not a.startswith("--") and "a" in a[1:]:
        chars = [c for c in a[1:] if c != "a"]
        norm.append("-" + "".join(chars) if chars else a)
    else:
        norm.append(a)
os.execv(REAL, [REAL] + norm)
"""

BEDTOOLS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bedtools", *args]) + "\n")
if os.environ.get("STUB_BEDTOOLS_FAIL") == "1":
    sys.exit(2)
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
stranded = "-s" in args
name_only = "-nameOnly" in args
out = []
for line in open(bed):
    if not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    chrom, start, end, primer = f[0], int(f[1]), int(f[2]), f[3]
    seq = seqs[chrom][start:end]
    strand = f[5] if len(f) > 5 else "+"
    if stranded and strand == "-":
        seq = seq.translate(comp)[::-1]
    header = primer if name_only else f"{chrom}:{start}-{end}"
    out.append(f">{header}\n{seq}\n")
with open(fo, "w") as fh:
    fh.write("".join(out))
"""

BOWTIE2_BUILD_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["bowtie2-build", *args]) + "\n")
if os.environ.get("STUB_BOWTIE2_BUILD_FAIL") == "1":
    sys.exit(2)
prefix = args[-1]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
for suffix in (".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2",
               ".rev.1.bt2", ".rev.2.bt2"):
    with open(prefix + suffix, "w") as fh:
        fh.write("BT2 " + suffix + "\n")
"""

MOSDEPTH_STUB = r"""
import gzip, json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(["mosdepth", *args]) + "\n")
if os.environ.get("STUB_MOSDEPTH_FAIL") == "1":
    sys.exit(2)
prefix = args[-2]
os.makedirs(os.path.dirname(prefix), exist_ok=True)
with open(prefix + ".mosdepth.summary.txt", "w") as fh:
    fh.write("chrom\tlength\tbases\tmean\tmin\tmax\nchr1\t16\t16\t1\t0\t2\n")
with open(prefix + ".mosdepth.global.dist.txt", "w") as fh:
    fh.write("0\t1.00\n")
with open(prefix + ".per-base.bed.gz", "wb") as fh:
    fh.write(gzip.compress(b"chr1\t1\t10\t5\n"))
with open(prefix + ".regions.bed.gz", "wb") as fh:
    fh.write(gzip.compress(b"chr1\t1\t10\t5\n"))
"""

KRAKEN2_BUILD_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps(args) + "\n")
fail_match = os.environ.get("STUB_KRAKEN2_BUILD_FAIL_MATCH")
if fail_match and any(fail_match == a for a in args):
    sys.exit(3)
if "--build" in args:
    db = args[args.index("--db") + 1]
    os.makedirs(db, exist_ok=True)
    with open(os.path.join(db, "hash.k2d"), "w") as fh:
        fh.write("HASH\n")
"""

PANGOLIN_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({
            "args": args,
            "XDG_CACHE_HOME": os.environ.get("XDG_CACHE_HOME"),
        }) + "\n")
if os.environ.get("STUB_PANGOLIN_UPDATE_FAIL") == "1":
    sys.exit(2)
datadir = args[args.index("--datadir") + 1]
os.makedirs(datadir, exist_ok=True)
with open(os.path.join(datadir, "pangolin_data.csv"), "w") as fh:
    fh.write("lineage,description\nB.1,stub\n")
"""


def make_tgz(path, files):
    with tarfile.open(path, "w:gz") as tf:
        for name, content in files.items():
            data = content.encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            info.mode = 0o644
            tf.addfile(info, io.BytesIO(data))


class BranchCoverageTestBase(RuleShellTestBase):
    def install_gnu_tool_shims(self):
        """macOS BSD grep/tar lack GNU -P / -taf semantics used by production.

        CI and the bench host provide GNU tools; only install delegating shims
        when the platform tool fails its probe so the production shell runs
        unchanged on both.
        """
        grep_path = shutil.which("grep")
        probe = subprocess.run(
            [grep_path, "-o", "-P", "^.*?/"], input="a/b\n",
            capture_output=True, text=True,
        )
        if probe.returncode != 0:
            self.py_stub("grep", GREP_SHIM.replace("{real!r}", repr(grep_path)))
        tar_path = shutil.which("tar")
        probe = subprocess.run(
            [tar_path, "-taf", str(self.wd.root / "reference/kraken2_db.tar.gz")],
            capture_output=True, text=True,
        )
        if probe.returncode != 0:
            self.py_stub("tar", TAR_SHIM.replace("{real!r}", repr(tar_path)))

    def install_python3(self):
        target = self.wd.stub_dir / "python3"
        target.write_text(f"#!/bin/sh\nexec {shlex.quote(PY)} \"$@\"\n")
        target.chmod(0o755)
        return target

    def args_log(self, name):
        log = self.wd.root / name
        return log, {"STUB_ARGS_LOG": str(log)}

    def read_calls(self, log):
        return [json.loads(line) for line in log.read_text().splitlines()]


class GunzipRulesTests(BranchCoverageTestBase):
    CASES = (
        ("gunzip_fasta", "fasta", "reference/gz_genome.fa.gz",
         "reference/genome.fa", ">chr1\nACGTACGTAC\n"),
        ("gunzip_gff", "gff", "reference/gz_genome.gff.gz",
         "reference/genome.gff",
         "##gff-version 3\nchr1\tstub\tgene\t1\t10\t.\t+\t.\tID=g1\n"),
        ("gunzip_primer_bed", "primer_bed", "reference/gz_primers.bed.gz",
         "reference/primers.bed", "chr1\t0\t4\tprimerL\t0\t+\n"),
    )

    def test_decompresses_exact_content_and_rerun_overwrites(self):
        for rule, cfg_key, in_rel, out_rel, text in self.CASES:
            with self.subTest(rule=rule):
                self.write_gz(in_rel, text)
                self.write(out_rel, "STALE\n")
                proc, _, outputs = self.assert_run_ok(
                    rule, config={cfg_key: in_rel}
                )
                self.assertEqual(outputs, [out_rel])
                self.assertEqual(self.wd.read(out_rel), text)
                self.assertGreater(self.wd.path(out_rel).stat().st_size, 0)

    def test_corrupt_gzip_fails_and_clears_stale_output(self):
        for rule, cfg_key, in_rel, out_rel, _ in self.CASES:
            with self.subTest(rule=rule):
                bad = in_rel + ".bad"
                self.write(bad, "not gzip\n")
                self.write(out_rel, "STALE\n")
                self.assert_run_fails(rule, config={cfg_key: bad})
                # shell redirection may leave a zero-byte output, but the
                # pre-existing STALE content must never survive the failure
                if self.wd.exists(out_rel):
                    self.assertEqual(self.wd.read(out_rel), "")


class UntarKraken2DbTests(BranchCoverageTestBase):
    def setUp(self):
        super().setUp()
        self.install_gnu_tool_shims()

    def test_single_top_level_directory_is_stripped_and_stale_cleared(self):
        make_tgz(self.wd.root / "reference/k2_single.tar.gz", {
            "human/hash.k2d": "HASH\n",
            "human/taxo.k2d": "TAXO\n",
        })
        self.write("reference/kraken2_db/stale.k2d", "STALE\n")
        proc, _, outputs = self.assert_run_ok(
            "untar_kraken2_db",
            config={"kraken2_db": "reference/k2_single.tar.gz"},
        )
        self.assertEqual(outputs, ["reference/kraken2_db"])
        self.assert_no_path("reference/kraken2_db/stale.k2d")
        self.assertEqual(self.wd.read("reference/kraken2_db/hash.k2d"), "HASH\n")
        self.assertEqual(self.wd.read("reference/kraken2_db/taxo.k2d"), "TAXO\n")
        self.assert_no_path("reference/kraken2_db/human/hash.k2d")

    def test_multiple_top_level_prefixes_keep_structure(self):
        make_tgz(self.wd.root / "reference/k2_multi.tar.gz", {
            "db1/hash.k2d": "H1\n",
            "db2/taxo.k2d": "T2\n",
        })
        self.assert_run_ok(
            "untar_kraken2_db",
            config={"kraken2_db": "reference/k2_multi.tar.gz"},
        )
        self.assertEqual(self.wd.read("reference/kraken2_db/db1/hash.k2d"), "H1\n")
        self.assertEqual(self.wd.read("reference/kraken2_db/db2/taxo.k2d"), "T2\n")
        self.assert_no_path("reference/kraken2_db/hash.k2d")

    def test_root_level_files_are_not_stripped(self):
        make_tgz(self.wd.root / "reference/k2_root.tar.gz", {
            "hash.k2d": "H\n",
            "taxo.k2d": "T\n",
        })
        self.assert_run_ok(
            "untar_kraken2_db",
            config={"kraken2_db": "reference/k2_root.tar.gz"},
        )
        self.assertEqual(self.wd.read("reference/kraken2_db/hash.k2d"), "H\n")
        self.assertEqual(self.wd.read("reference/kraken2_db/taxo.k2d"), "T\n")

    def test_corrupt_tarball_fails_and_clears_stale_output(self):
        self.write("reference/bad.tar.gz", "not a tar archive\n")
        self.write("reference/kraken2_db/stale.k2d", "STALE\n")
        self.assert_run_fails(
            "untar_kraken2_db", config={"kraken2_db": "reference/bad.tar.gz"}
        )
        self.assert_no_path("reference/kraken2_db/stale.k2d")

    def test_refuses_to_delete_input_inside_output_directory(self):
        rel = "reference/kraken2_db/input.tar.gz"
        (self.wd.root / rel).parent.mkdir(parents=True, exist_ok=True)
        make_tgz(self.wd.root / rel, {"human/hash.k2d": "HASH\n"})
        self.write("reference/kraken2_db/stale.k2d", "STALE\n")
        absolute = os.path.realpath(self.wd.root / rel)
        for spec in (rel, absolute):
            with self.subTest(input_path=spec):
                proc, _, _ = self.assert_run_fails(
                    "untar_kraken2_db", config={"kraken2_db": spec}
                )
                self.assertIn(
                    "refusing to clear output directory", proc.stderr
                )
                self.assertTrue(self.wd.exists(rel), rel)
                self.assertEqual(
                    self.wd.read("reference/kraken2_db/stale.k2d"), "STALE\n"
                )


class Kraken2BuildTests(BranchCoverageTestBase):
    def _setup(self):
        self.py_stub("kraken2-build", KRAKEN2_BUILD_STUB)
        return self.args_log("kraken2_build_args.log")

    def test_default_database_name_when_kraken2_db_empty(self):
        log, env = self._setup()
        self.write("reference/kraken2_db/stale.k2d", "STALE\n")
        self.assert_run_ok(
            "kraken2_build", config={"kraken2_db": ""}, env_extra=env
        )
        self.assertEqual(self.read_calls(log), [
            ["--db", "reference/kraken2_db", "--threads", "2",
             "--download-taxonomy"],
            ["--db", "reference/kraken2_db", "--threads", "2",
             "--download-library", "human"],
            ["--db", "reference/kraken2_db", "--threads", "2", "--build"],
        ])
        self.assert_no_path("reference/kraken2_db/stale.k2d")
        self.assertEqual(self.wd.read("reference/kraken2_db/hash.k2d"), "HASH\n")

    def test_custom_database_name_is_forwarded(self):
        log, env = self._setup()
        self.assert_run_ok(
            "kraken2_build",
            config={"kraken2_db": "", "kraken2_db_name": "viral"},
            env_extra=env,
        )
        calls = self.read_calls(log)
        self.assertEqual(calls[1][-2:], ["--download-library", "viral"])

    def test_failure_mid_build_fails_and_clears_stale_output(self):
        log, env = self._setup()
        env["STUB_KRAKEN2_BUILD_FAIL_MATCH"] = "--build"
        self.write("reference/kraken2_db/stale.k2d", "STALE\n")
        self.assert_run_fails(
            "kraken2_build", config={"kraken2_db": ""}, env_extra=env
        )
        self.assert_no_path("reference/kraken2_db/stale.k2d")
        self.assertEqual(len(self.read_calls(log)), 3)

    def test_uses_declared_output_path(self):
        log, env = self._setup()
        custom = "reference/custom_kraken2_db"
        self.write(f"{custom}/stale.k2d", "STALE\n")
        _, _, outputs = self.assert_run_ok(
            "kraken2_build", config={"kraken2_db": ""},
            output_override={0: custom}, env_extra=env,
        )
        self.assertEqual(outputs, [custom])
        self.assert_no_path(f"{custom}/stale.k2d")
        self.assertEqual(self.wd.read(f"{custom}/hash.k2d"), "HASH\n")
        calls = self.read_calls(log)
        self.assertEqual([c[1] for c in calls], [custom, custom, custom])


class GetPrimerFastaTests(BranchCoverageTestBase):
    def _setup(self):
        self.py_stub("bedtools", BEDTOOLS_STUB)
        self.write("reference/genome.fa", ">chr1\nAAAACCCCGGGGTTTT\n")
        self.write(
            "reference/primers.bed",
            "chr1\t0\t4\tprimerL\t0\t+\n"
            "chr1\t4\t8\tprimerR\t0\t-\n",
        )
        return self.args_log("bedtools_args.log")

    def test_bedtools_args_and_stranded_named_output(self):
        log, env = self._setup()
        self.write("reference/primers.fa", "STALE\n")
        proc, _, outputs = self.assert_run_ok("get_primer_fasta", env_extra=env)
        self.assertEqual(outputs, ["reference/primers.fa"])
        self.assertEqual(
            self.wd.read("reference/primers.fa"),
            ">primerL\nAAAA\n>primerR\nGGGG\n",
        )
        self.assertEqual(self.read_calls(log), [[
            "bedtools", "getfasta", "-s", "-nameOnly",
            "-fi", "reference/genome.fa",
            "-bed", "reference/primers.bed",
            "-fo", "reference/primers.fa",
        ]])

    def test_failure_clears_stale_output(self):
        log, env = self._setup()
        env["STUB_BEDTOOLS_FAIL"] = "1"
        self.write("reference/primers.fa", "STALE\n")
        self.assert_run_fails("get_primer_fasta", env_extra=env)
        self.assert_no_path("reference/primers.fa")


class BuildBowtie2IndexTests(BranchCoverageTestBase):
    OUTPUTS = [
        "reference/bowtie2/genome.fa.1.bt2",
        "reference/bowtie2/genome.fa.2.bt2",
        "reference/bowtie2/genome.fa.3.bt2",
        "reference/bowtie2/genome.fa.4.bt2",
        "reference/bowtie2/genome.fa.rev.1.bt2",
        "reference/bowtie2/genome.fa.rev.2.bt2",
    ]

    def _setup(self):
        self.py_stub("bowtie2-build", BOWTIE2_BUILD_STUB)
        self.write("reference/genome.fa", ">chr1\nACGT\n")
        return self.args_log("bowtie2_build_args.log")

    def test_args_and_all_index_outputs(self):
        log, env = self._setup()
        for rel in self.OUTPUTS:
            self.write(rel, "STALE\n")
        proc, _, outputs = self.assert_run_ok(
            "build_bowtie2_index", env_extra=env
        )
        self.assertEqual(outputs, self.OUTPUTS)
        for rel in self.OUTPUTS:
            self.assertTrue(self.wd.exists(rel), rel)
            self.assertIn("BT2", self.wd.read(rel))
            self.assertNotIn("STALE", self.wd.read(rel))
        self.assertEqual(self.read_calls(log), [[
            "bowtie2-build", "--seed", "1", "--threads", "2",
            "reference/genome.fa", "reference/bowtie2/genome.fa",
        ]])

    def test_failure_clears_stale_outputs(self):
        log, env = self._setup()
        env["STUB_BOWTIE2_BUILD_FAIL"] = "1"
        for rel in self.OUTPUTS:
            self.write(rel, "STALE\n")
        self.assert_run_fails("build_bowtie2_index", env_extra=env)
        for rel in self.OUTPUTS:
            self.assert_no_path(rel)


class MosdepthGenomeWgsTests(BranchCoverageTestBase):
    OUTPUTS = [
        "variants/bowtie2/mosdepth/_work/genome/S1.mosdepth.summary.txt",
        "variants/bowtie2/mosdepth/_work/genome/S1.mosdepth.global.dist.txt",
        "variants/bowtie2/mosdepth/_work/genome/S1.per-base.bed.gz",
        "variants/bowtie2/mosdepth/_work/genome/S1.regions.bed.gz",
    ]

    def _setup(self):
        self.py_stub("mosdepth", MOSDEPTH_STUB)
        self.write("variants/bowtie2/S1.analysis.sorted.bam", "BAM\n")
        return self.args_log("mosdepth_args.log")

    def test_args_outputs_and_rerun(self):
        log, env = self._setup()
        for rel in self.OUTPUTS:
            self.write(rel, "STALE\n")
        proc, _, outputs = self.assert_run_ok(
            "mosdepth_genome_wgs", env_extra=env
        )
        self.assertEqual(outputs, self.OUTPUTS)
        for rel in self.OUTPUTS:
            self.assertTrue(self.wd.exists(rel), rel)
            self.assertGreater(self.wd.path(rel).stat().st_size, 0)
        self.assertIn("chr1\t16\t16\t1", self.wd.read(self.OUTPUTS[0]))
        self.assertEqual(self.wd.read(self.OUTPUTS[1]), "0\t1.00\n")
        for rel in self.OUTPUTS[2:]:
            with gzip.open(self.wd.root / rel, "rt") as fh:
                self.assertEqual(fh.read(), "chr1\t1\t10\t5\n")
        calls = self.read_calls(log)
        self.assertEqual(len(calls), 1)
        call = calls[0]
        self.assertEqual(call[:6], [
            "mosdepth", "--threads", "2", "--fast-mode", "--by", "200",
        ])
        self.assertTrue(call[6].endswith("/S1"), call[6])
        self.assertIn("mosdepth_genome_wgs_S1.", call[6])
        self.assertEqual(call[7], "variants/bowtie2/S1.analysis.sorted.bam")

    def test_failure_clears_stale_outputs(self):
        log, env = self._setup()
        env["STUB_MOSDEPTH_FAIL"] = "1"
        for rel in self.OUTPUTS:
            self.write(rel, "STALE\n")
        self.assert_run_fails("mosdepth_genome_wgs", env_extra=env)
        for rel in self.OUTPUTS:
            self.assert_no_path(rel)


class PangolinUpdateDataTests(BranchCoverageTestBase):
    def _setup(self):
        self.py_stub("pangolin", PANGOLIN_STUB)
        return self.args_log("pangolin_args.log")

    def test_update_data_args_and_rerun(self):
        log, env = self._setup()
        self.write("reference/pangolin_db/stale.txt", "STALE\n")
        proc, _, outputs = self.assert_run_ok(
            "pangolin_updatedata", config={"pango_database": ""}, env_extra=env
        )
        self.assertEqual(outputs, ["reference/pangolin_db"])
        self.assert_no_path("reference/pangolin_db/stale.txt")
        self.assertEqual(
            self.wd.read("reference/pangolin_db/pangolin_data.csv"),
            "lineage,description\nB.1,stub\n",
        )
        calls = self.read_calls(log)
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["args"], [
            "--update-data", "--threads", "2",
            "--datadir", "reference/pangolin_db",
        ])
        self.assertEqual(calls[0]["XDG_CACHE_HOME"], "/tmp/.cache")

    def test_failure_clears_stale_output(self):
        log, env = self._setup()
        env["STUB_PANGOLIN_UPDATE_FAIL"] = "1"
        self.write("reference/pangolin_db/stale.txt", "STALE\n")
        self.assert_run_fails(
            "pangolin_updatedata", config={"pango_database": ""}, env_extra=env
        )
        self.assert_no_path("reference/pangolin_db/stale.txt")

    def test_uses_declared_output_path(self):
        log, env = self._setup()
        custom = "reference/custom_pangolin_db"
        self.write(f"{custom}/stale.txt", "STALE\n")
        _, _, outputs = self.assert_run_ok(
            "pangolin_updatedata", config={"pango_database": ""},
            output_override={0: custom}, env_extra=env,
        )
        self.assertEqual(outputs, [custom])
        self.assert_no_path(f"{custom}/stale.txt")
        self.assertEqual(
            self.wd.read(f"{custom}/pangolin_data.csv"),
            "lineage,description\nB.1,stub\n",
        )
        calls = self.read_calls(log)
        self.assertEqual(calls[0]["args"][-1], custom)


class NextcladeCladeMqcTests(BranchCoverageTestBase):
    DIR = "variants/ivar/consensus/bcftools/nextclade"
    OUT = f"{DIR}/nextclade_clade_mqc.tsv"

    def setUp(self):
        super().setUp()
        self.install_python3()

    def test_semicolon_csv_empty_clade_and_row_order(self):
        self.write(
            f"{self.DIR}/S1.csv",
            "seqName;clade;nextclade_pango\nS1;20I (Alpha, V1);B.1\n",
        )
        self.write(f"{self.DIR}/S10.csv", "seqName;clade\nS10;21K (Omicron)\n")
        self.write(f"{self.DIR}/S2.csv", "seqName;clade\nS2;\n")
        self.write(f"{self.DIR}/S3.csv", "seqName;clade\n")
        self.write(f"{self.DIR}/S4.csv", "seqName;other\nS4;x\n")
        self.write(self.OUT, "STALE\n")
        proc, _, outputs = self.assert_run_ok("nextclade_clade_mqc")
        self.assertEqual(outputs, [self.OUT])
        self.assertEqual(
            self.wd.read(self.OUT),
            "Sample\tclade\n"
            "S1\t20I (Alpha, V1)\n"
            "S10\t21K (Omicron)\n"
            "S2\t\n"
            "S4\t\n",
        )

    def test_no_csv_rewrites_stale_output_to_header_only(self):
        self.write(f"{self.DIR}/placeholder.txt", "no csv\n")
        self.write(self.OUT, "Sample\tclade\nOLD\tSTALE\n")
        self.assert_run_ok("nextclade_clade_mqc")
        self.assertEqual(self.wd.read(self.OUT), "Sample\tclade\n")

    def test_unreadable_csv_fails_and_clears_stale_output(self):
        (self.wd.root / self.DIR / "bad.csv").mkdir(parents=True)
        self.write(self.OUT, "Sample\tclade\nOLD\tSTALE\n")
        self.assert_run_fails("nextclade_clade_mqc")
        self.assert_no_path(self.OUT)


if __name__ == "__main__":
    import unittest
    unittest.main()
