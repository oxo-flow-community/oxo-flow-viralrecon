"""Executed shell tests for assembly/QC, reference-build and plot rules.

Phase-2 coverage for the ten previously plan-only rules (prepare_genome,
build_snpeff_db, make_blast_db, bandage, quast_assembly, abacas,
plot_base_density, abacas_unicycler, abacas_minia, quast_assembly_minia) and
their assembler twins (bandage_unicycler, quast_assembly_unicycler).  Every
test runs the exact production shell from main.oxoflow under bash with
deterministic boundary stubs, asserting arguments, numeric/content outputs,
failure injection, stale-output clearing, scratch cleanup, guarded output
validation and mutation self-tests that removing a guard breaks the test.
"""

import gzip
import json
import os
import subprocess

from rule_test_base import RuleShellTestBase


# ---------------------------------------------------------------------------
# Boundary stubs
# ---------------------------------------------------------------------------

SAMTOOLS_FAIDX_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SAMTOOLS_FAIL") == "1":
    sys.exit(2)
if not args or args[0] != "faidx" or len(args) != 2:
    sys.exit(3)
path = args[1]
if not os.path.isfile(path):
    sys.exit(4)
raw = open(path, "rb").read()
if not raw:
    sys.exit(5)
records = []
name = None
seqlines = []
for line in raw.decode().splitlines():
    if line.startswith(">"):
        if name is not None:
            records.append((name, seqlines))
        name = line[1:].split()[0]
        seqlines = []
    else:
        seqlines.append(line)
if name is not None:
    records.append((name, seqlines))
if not records:
    sys.exit(6)
if os.environ.get("STUB_SAMTOOLS_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_SAMTOOLS_EMPTY") == "1":
    open(path + ".fai", "w").close()
    sys.exit(0)
out = []
offset = 0
lines = raw.decode().splitlines(keepends=True)
idx = 0
for rname, rseq in records:
    header = lines[idx]
    offset = sum(len(x.encode()) for x in lines[:idx])
    seq_bytes = sum(len(x.encode()) for x in lines[idx + 1:idx + 1 + len(rseq)])
    first = rseq[0] if rseq else ""
    length = sum(len(x) for x in rseq)
    linebases = len(first)
    linewidth = len(lines[idx + 1].rstrip("\n")) + (1 if lines[idx + 1].endswith("\n") else 0) if rseq else 0
    out.append(f"{rname}\t{length}\t{offset + len(header.encode())}\t{linebases}\t{linewidth}\n")
    idx += 1 + len(rseq)
open(path + ".fai", "w").write("".join(out))
"""

SNPEFF_BUILD_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_SNPEFF_FAIL") == "1":
    sys.exit(1)
if "-config" not in args or "-dataDir" not in args:
    print("missing -config/-dataDir", file=sys.stderr)
    sys.exit(2)
config = args[args.index("-config") + 1]
data_dir = args[args.index("-dataDir") + 1]
if not os.path.isfile(config):
    print("config does not exist: " + config, file=sys.stderr)
    sys.exit(3)
if not os.path.isdir(data_dir):
    print("dataDir does not exist: " + data_dir, file=sys.stderr)
    sys.exit(4)
if "-gff3" not in args:
    print("missing -gff3", file=sys.stderr)
    sys.exit(5)
genome_dir = os.path.join(data_dir, "genome")
os.makedirs(genome_dir, exist_ok=True)
if os.environ.get("STUB_SNPEFF_EMPTY") == "1":
    sys.exit(0)
open(os.path.join(genome_dir, "snpEffectPredictor.bin"), "w").write(
    "PREDICTOR\t" + args[-1] + "\n")
print("snpEff build ok")
"""

MAKEBLASTDB_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_MAKEBLASTDB_FAIL") == "1":
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1]
inp = opt("-in")
out = opt("-out")
if "-parse_seqids" not in args or opt("-dbtype") != "nucl":
    sys.exit(3)
if not os.path.isfile(inp):
    sys.exit(4)
records = 0
letters = 0
for line in open(inp):
    line = line.strip()
    if not line:
        continue
    if line.startswith(">"):
        records += 1
    else:
        letters += len(line)
if records == 0 or letters == 0:
    sys.exit(5)
omit = os.environ.get("STUB_MAKEBLASTDB_OMIT", "")
empty = os.environ.get("STUB_MAKEBLASTDB_EMPTY", "")
payload = {
    ".nin": f"NIN\t{records}\t{letters}\n",
    ".nsq": f"NSQ\t{letters}\n",
    ".nhr": f"NHR\t{records}\n",
    ".ndb": "NDB\n",
    ".not": "NOT\n",
    ".ntf": "NTF\n",
    ".nto": "NTO\n",
}
for suffix, text in payload.items():
    if suffix == omit:
        continue
    path = out + suffix
    if suffix == empty:
        open(path, "w").close()
    else:
        open(path, "w").write(text)
"""

BANDAGE_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if args[:1] != ["image"] or len(args) != 5:
    sys.exit(2)
gfa, out, flag, height = args[1], args[2], args[3], args[4]
if flag != "--height" or height != "1000":
    sys.exit(3)
if not os.path.isfile(gfa):
    sys.exit(4)
graph = open(gfa).read()
if not graph.strip() or not (graph.startswith("H\t") or graph.startswith("S\t") or graph.startswith("L\t")):
    print("Could not load graph", file=sys.stderr)
    sys.exit(5)
if os.environ.get("STUB_BANDAGE_FAIL") == "1":
    sys.exit(6)
if os.environ.get("STUB_BANDAGE_FAIL_ON") and out.endswith(os.environ["STUB_BANDAGE_FAIL_ON"]):
    sys.exit(7)
if os.environ.get("STUB_BANDAGE_OMIT") and out.endswith(os.environ["STUB_BANDAGE_OMIT"]):
    sys.exit(0)
if os.environ.get("STUB_BANDAGE_EMPTY") and out.endswith(os.environ["STUB_BANDAGE_EMPTY"]):
    open(out, "w").close()
    sys.exit(0)
lines = len(graph.splitlines())
if out.endswith(".png"):
    open(out, "wb").write(b"\x89PNG\r\n\x1a\n" + f"graph-lines={lines}\n".encode())
else:
    open(out, "w").write(f"<svg>\n<desc>lines={lines}</desc>\n</svg>\n")
"""

QUAST_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_QUAST_FAIL") == "1":
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1] if name in args else None
out = opt("--output-dir")
if not out:
    sys.exit(3)
inputs = []
skip = False
value_opts = {"--output-dir", "-r", "--features", "--threads"}
i = 0
while i < len(args):
    a = args[i]
    if a in value_opts:
        i += 2
        continue
    inputs.append(a)
    i += 1
if not inputs:
    sys.exit(4)
rows = []
for path in inputs:
    if not os.path.isfile(path):
        sys.exit(5)
    name = os.path.basename(path)
    n = 0
    length = 0
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            n += 1
        else:
            length += len(line)
    # Real QUAST drops zero-byte/empty assemblies from multi-input runs and
    # exits nonzero only when no valid assembly remains (quast_libs/qutils.py
    # parallel_correct_contigs).
    if n == 0:
        continue
    rows.append((name, n, length))
if not rows:
    sys.exit(6)
contigs_dir = os.path.join(out, "contigs_reports")
os.makedirs(contigs_dir, exist_ok=True)
if os.environ.get("STUB_QUAST_OMIT") == "1":
    sys.exit(0)
if os.environ.get("STUB_QUAST_EMPTY") == "1":
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "report.tsv"), "w").close()
    sys.exit(0)
os.makedirs(out, exist_ok=True)
if os.environ.get("STUB_QUAST_NOHEADER") == "1":
    open(os.path.join(out, "report.tsv"), "w").write("BadHeader\tx\n")
else:
    text = "Assembly\t# contigs\tTotal length\n"
    for name, n, length in rows:
        text += f"{name}\t{n}\t{length}\n"
    open(os.path.join(out, "report.tsv"), "w").write(text)
open(os.path.join(out, "report.html"), "w").write("<html>quast</html>\n")
if os.environ.get("STUB_QUAST_FAIL_AFTER") == "1":
    sys.exit(3)
"""

ABACAS_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
if os.environ.get("STUB_ABACAS_FAIL") == "1":
    sys.exit(2)
def opt(name):
    return args[args.index(name) + 1]
ref = opt("-r")
query = opt("-q")
prefix = opt("-o")
if "-m" not in args or opt("-p") != "nucmer":
    sys.exit(3)
if not os.path.isfile(ref) or not os.path.isfile(query):
    sys.exit(4)
if not open(query).read().strip():
    sys.exit(5)
omit = os.environ.get("STUB_ABACAS_OMIT", "")
if os.environ.get("STUB_ABACAS_FAIL_AFTER") == "1":
    open(prefix + ".bin", "w").write("partial\n")
    sys.exit(6)
if omit != prefix + ".bin":
    open(prefix + ".bin", "w").write("c2\t10\t20\nc1\t0\t10\n")
    if os.environ.get("STUB_ABACAS_EMPTY_BIN") == "1":
        open(prefix + ".bin", "w").close()
if omit != "nucmer.delta":
    open("nucmer.delta", "w").write(f"REF {ref}\nQRY {query}\n")
if omit != "nucmer.filtered.delta":
    open("nucmer.filtered.delta", "w").write(f"FILTERED {query}\n")
if omit != "nucmer.tiling":
    open("nucmer.tiling", "w").write("TILING\t2\nc1\t1\t10\nc2\t11\t20\n")
if omit != "unused_contigs.out":
    if os.environ.get("STUB_ABACAS_EMPTY_UNUSED") == "1":
        open("unused_contigs.out", "w").close()
    else:
        open("unused_contigs.out", "w").write("unused\t0\n")
open("nucmer.error", "w").write("scratch\n")
open(prefix + ".fasta", "w").write(">scratch\nACGT\n")
"""

RSCRIPT_BASE_DENSITY_STUB = r"""
import json, os, sys
args = sys.argv[1:]
log = os.environ.get("STUB_ARGS_LOG")
if log:
    with open(log, "a") as fh:
        fh.write(json.dumps({"args": args, "cwd": os.getcwd()}) + "\n")
def opt(name):
    return args[args.index(name) + 1]
fasta = opt("--fasta_files")
prefix = opt("--prefixes")
outdir = opt("--output_dir")
if os.environ.get("STUB_RSCRIPT_FAIL") == "1":
    sys.exit(3)
if not os.path.isfile(fasta):
    sys.exit(4)
raw = open(fasta).read().splitlines()
seq = ""
seen = False
for line in raw:
    if line.startswith(">"):
        if seen:
            break
        seen = True
    else:
        seq += line.strip().upper()
if not seq:
    sys.exit(5)
counts = {}
for ch in seq:
    counts[ch] = counts.get(ch, 0) + 1
total = sum(counts.values())
order = [b for b in ("A", "C", "T", "G", "N") if b in counts]
order += sorted(b for b in counts if b not in order)
os.makedirs(outdir, exist_ok=True)
def target(suffix):
    return os.path.join(outdir, prefix + suffix)
omit = os.environ.get("STUB_RSCRIPT_OMIT", "")
empty = os.environ.get("STUB_RSCRIPT_EMPTY", "")
badheader = os.environ.get("STUB_RSCRIPT_BADHEADER", "")
def emit(suffix, text):
    if suffix == omit:
        return
    if suffix == empty:
        open(target(suffix), "w").close()
        return
    open(target(suffix), "w").write(text)
if badheader == "base_counts.tsv":
    counts_text = "wrong_header\tx\n"
else:
    counts_text = "base\tfreq\tperc\n"
    for b in order:
        pct = 100.0 * counts[b] / total
        pct_s = str(int(pct)) if pct == int(pct) else ("%.6f" % pct).rstrip("0").rstrip(".")
        counts_text += f"{b}\t{counts[b]}\t{pct_s}\n"
emit(".base_counts.tsv", counts_text)
emit(".base_counts.pdf", "%PDF-1.4 base counts\n")
nruns = []
i = 0
while i < len(seq):
    if seq[i] == "N":
        j = i
        while j < len(seq) and seq[j] == "N":
            j += 1
        nruns.append((i + 1, j - i))
        i = j
    else:
        i += 1
if badheader == "N_run.tsv":
    nrun_text = "wrong_header\tx\n"
else:
    nrun_text = "start\twidth\n" + "".join(f"{s}\t{w}\n" for s, w in nruns)
emit(".N_run.tsv", nrun_text)
emit(".ACTG_density.pdf", "%PDF-1.4 actg density\n")
"""


def make_gz_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


class Phase2Base(RuleShellTestBase):
    def reset(self):
        try:
            self._tmp.cleanup()
        except Exception:
            pass
        self.setUp()

    def setup_tmpdir(self):
        self.tmpdir = self.wd.root / "tmp"
        self.tmpdir.mkdir(exist_ok=True)
        return {"TMPDIR": str(self.tmpdir)}

    def assert_scratch_clean(self, rel=None):
        target = self.wd.root / rel if rel else self.tmpdir
        self.assertEqual(list(target.iterdir()), [],
                         f"scratch leftover under {target}")

    def run_custom_shell(self, shell, env_extra=None):
        script = self.wd.root / "_mutated_rule.sh"
        script.write_text(shell)
        env = self.wd.env.copy()
        tmp = self.wd.root / "tmp"
        tmp.mkdir(exist_ok=True)
        env.setdefault("TMPDIR", str(tmp))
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


# ---------------------------------------------------------------------------
# prepare_genome
# ---------------------------------------------------------------------------

class PrepareGenomeTests(Phase2Base):
    FASTA = ">chr1\nACGTACGTAC\n>chr2\nTTTT\n"
    FAI = "chr1\t10\t6\t10\t11\nchr2\t4\t23\t4\t5\n"
    SIZES = "chr1\t10\nchr2\t4\n"

    def _setup(self):
        self.py_stub("samtools", SAMTOOLS_FAIDX_STUB)
        self.write("reference/genome.fa", self.FASTA)
        env = self.setup_tmpdir()
        log = self.wd.root / "samtools.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def test_faidx_args_and_exact_fai_sizes_content(self):
        log, env = self._setup()
        self.write("reference/genome.fa.fai", "STALE\n")
        self.write("reference/genome.sizes", "STALE\n")
        proc, _, outputs = self.assert_run_ok("prepare_genome", env_extra=env)
        self.assertEqual(outputs, ["reference/genome.fa.fai", "reference/genome.sizes"])
        self.assertEqual(self.wd.read(outputs[0]), self.FAI)
        self.assertEqual(self.wd.read(outputs[1]), self.SIZES)
        calls = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual(len(calls), 1)
        self.assertEqual(calls[0]["args"], ["faidx", "reference/genome.fa"])
        self.assert_scratch_clean()

    def test_rerun_replaces_stale_outputs(self):
        log, env = self._setup()
        self.assert_run_ok("prepare_genome", env_extra=env)
        self.write("reference/genome.fa.fai", "OLD_FAI\n")
        self.write("reference/genome.sizes", "OLD_SIZES\n")
        self.assert_run_ok("prepare_genome", env_extra=env)
        self.assertEqual(self.wd.read("reference/genome.fa.fai"), self.FAI)
        self.assertEqual(self.wd.read("reference/genome.sizes"), self.SIZES)
        self.assert_scratch_clean()

    def test_failure_clears_stale_outputs(self):
        log, env = self._setup()
        env["STUB_SAMTOOLS_FAIL"] = "1"
        self.write("reference/genome.fa.fai", "STALE\n")
        self.write("reference/genome.sizes", "STALE\n")
        self.assert_run_fails("prepare_genome", env_extra=env)
        self.assert_no_path("reference/genome.fa.fai")
        self.assert_no_path("reference/genome.sizes")
        self.assert_scratch_clean()

    def test_empty_index_fails_closed(self):
        log, env = self._setup()
        env["STUB_SAMTOOLS_EMPTY"] = "1"
        self.write("reference/genome.fa.fai", "STALE\n")
        self.write("reference/genome.sizes", "STALE\n")
        self.assert_run_fails("prepare_genome", env_extra=env)
        self.assert_no_path("reference/genome.fa.fai")
        self.assert_no_path("reference/genome.sizes")
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        log, env = self._setup()
        self.write("reference/genome.fa.fai", "STALE\n")
        self.write("reference/genome.sizes", "STALE\n")
        shell = self.expand_shell("prepare_genome")
        mutated = self.remove_clear_line(
            shell, ["reference/genome.fa.fai", "reference/genome.sizes"])
        env["STUB_SAMTOOLS_FAIL"] = "1"
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertTrue(self.wd.exists("reference/genome.fa.fai"))
        self.assertTrue(self.wd.exists("reference/genome.sizes"))

    def test_output_guard_mutation_accepts_empty_index(self):
        log, env = self._setup()
        env["STUB_SAMTOOLS_EMPTY"] = "1"
        shell = self.expand_shell("prepare_genome")
        mutated, removed = self.remove_guard_lines(shell, "prepare_genome")
        self.assertGreaterEqual(removed, 2)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.wd.exists("reference/genome.fa.fai"))
        self.assertEqual(self.wd.read("reference/genome.sizes"), "")


# ---------------------------------------------------------------------------
# build_snpeff_db
# ---------------------------------------------------------------------------

class BuildSnpeffDbTests(Phase2Base):
    def _setup(self):
        self.py_stub("snpEff", SNPEFF_BUILD_STUB)
        self.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
        self.write(
            "reference/genome.gff",
            "##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n",
        )
        env = self.setup_tmpdir()
        log = self.wd.root / "snpeff.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def _assert_published(self):
        root = self.wd.root
        self.assertEqual(self.wd.read("reference/snpeff.config"),
                         "genome.genome : genome\n")
        db = root / "reference/snpeff_db"
        self.assertTrue((db / "genome/snpEffectPredictor.bin").is_file())
        self.assertEqual((db / "genome/snpEffectPredictor.bin").read_text(),
                         "PREDICTOR\tgenome\n")
        genes = db / "genome/genes.gff"
        genome = db / "genomes/genome.fa"
        self.assertTrue(genes.is_symlink())
        self.assertTrue(genome.is_symlink())
        self.assertEqual(genes.resolve(), (root / "reference/genome.gff").resolve())
        self.assertEqual(genome.resolve(), (root / "reference/genome.fa").resolve())
        self.assertTrue(genes.is_file())
        self.assertTrue(genome.is_file())

    def test_builds_gff3_db_with_symlinks_and_clears_stale(self):
        log, env = self._setup()
        self.write("reference/snpeff_db/stale.bin", "STALE\n")
        self.write("reference/snpeff.config", "STALE\n")
        proc, _, outputs = self.assert_run_ok("build_snpeff_db", env_extra=env)
        self.assertEqual(outputs, ["reference/snpeff_db", "reference/snpeff.config"])
        self.assert_no_path("reference/snpeff_db/stale.bin")
        self._assert_published()
        calls = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[:2], ["-Xmx1024m", "build"])
        self.assertIn("-gff3", args)
        self.assertNotIn("-gtf22", args)
        self.assertIn("-v", args)
        self.assertEqual(args[-1], "genome")
        self.assertIn("-Xmx1024m", args)
        self.assertNotEqual(os.path.realpath(calls[0]["cwd"]),
                            os.path.realpath(self.wd.root))
        self.assert_scratch_clean()

    def test_rerun_removes_stale_db_files(self):
        log, env = self._setup()
        self.assert_run_ok("build_snpeff_db", env_extra=env)
        self.write("reference/snpeff_db/stale.extra", "STALE\n")
        self.assert_run_ok("build_snpeff_db", env_extra=env)
        self.assert_no_path("reference/snpeff_db/stale.extra")
        self._assert_published()

    def test_failure_clears_stale_outputs(self):
        log, env = self._setup()
        env["STUB_SNPEFF_FAIL"] = "1"
        self.write("reference/snpeff_db/stale.bin", "STALE\n")
        self.write("reference/snpeff.config", "STALE\n")
        self.assert_run_fails("build_snpeff_db", env_extra=env)
        self.assert_no_path("reference/snpeff_db")
        self.assert_no_path("reference/snpeff.config")
        self.assert_scratch_clean()

    def test_missing_predictor_fails_closed(self):
        log, env = self._setup()
        env["STUB_SNPEFF_EMPTY"] = "1"
        self.write("reference/snpeff_db/stale.bin", "STALE\n")
        self.write("reference/snpeff.config", "STALE\n")
        proc, _, _ = self.assert_run_fails("build_snpeff_db", env_extra=env)
        self.assertIn("snpEffectPredictor.bin", proc.stderr)
        self.assert_no_path("reference/snpeff_db")
        self.assert_no_path("reference/snpeff.config")
        self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        log, env = self._setup()
        self.write("reference/snpeff_db/stale.bin", "STALE\n")
        self.write("reference/snpeff.config", "STALE\n")
        shell = self.expand_shell("build_snpeff_db")
        mutated = self.remove_clear_line(
            shell, ["reference/snpeff_db", "reference/snpeff.config"])
        env["STUB_SNPEFF_FAIL"] = "1"
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertTrue(self.wd.exists("reference/snpeff_db/stale.bin"))
        self.assertEqual(self.wd.read("reference/snpeff.config"), "STALE\n")

    def test_output_guard_mutation_accepts_missing_predictor(self):
        log, env = self._setup()
        env["STUB_SNPEFF_EMPTY"] = "1"
        shell = self.expand_shell("build_snpeff_db")
        mutated, removed = self.remove_guard_lines(shell, "build_snpeff_db")
        self.assertGreaterEqual(removed, 3)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.wd.exists("reference/snpeff_db"))
        self.assertEqual(self.wd.read("reference/snpeff.config"),
                         "genome.genome : genome\n")
        self.assert_no_path("reference/snpeff_db/genome/snpEffectPredictor.bin")


# ---------------------------------------------------------------------------
# make_blast_db
# ---------------------------------------------------------------------------

class MakeBlastDbTests(Phase2Base):
    def _setup(self):
        self.py_stub("makeblastdb", MAKEBLASTDB_STUB)
        self.write("reference/genome.fa", ">chr1\nACGTACGTAC\n>chr2\nTTTT\n")
        env = self.setup_tmpdir()
        log = self.wd.root / "makeblastdb.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def test_args_numeric_outputs_and_companion_files(self):
        log, env = self._setup()
        self.write("reference/blastdb/stale.xx", "STALE\n")
        proc, _, outputs = self.assert_run_ok("make_blast_db", env_extra=env)
        self.assertEqual(outputs, [
            "reference/blastdb/genome.fa.nin",
            "reference/blastdb/genome.fa.nsq",
            "reference/blastdb/genome.fa.nhr",
        ])
        self.assert_no_path("reference/blastdb/stale.xx")
        self.assertEqual(self.wd.read("reference/blastdb/genome.fa.nin"),
                         "NIN\t2\t14\n")
        self.assertEqual(self.wd.read("reference/blastdb/genome.fa.nsq"),
                         "NSQ\t14\n")
        self.assertEqual(self.wd.read("reference/blastdb/genome.fa.nhr"),
                         "NHR\t2\n")
        for suffix in ("ndb", "not", "ntf", "nto"):
            self.assertTrue(self.wd.exists(f"reference/blastdb/genome.fa.{suffix}"), suffix)
        calls = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[args.index("-in") + 1], "reference/genome.fa")
        out = args[args.index("-out") + 1]
        self.assertTrue(out.endswith("/genome.fa"), out)
        self.assertNotIn("reference/blastdb", out)
        self.assertIn("-parse_seqids", args)
        self.assertEqual(args[args.index("-dbtype") + 1], "nucl")
        self.assert_scratch_clean()

    def test_failure_clears_stale_database_dir(self):
        log, env = self._setup()
        env["STUB_MAKEBLASTDB_FAIL"] = "1"
        self.write("reference/blastdb/genome.fa.nin", "STALE\n")
        self.write("reference/blastdb/stale.xx", "STALE\n")
        self.assert_run_fails("make_blast_db", env_extra=env)
        self.assert_no_path("reference/blastdb")
        self.assert_scratch_clean()

    def test_missing_or_empty_declared_files_fail_closed(self):
        for env_name, value in (("STUB_MAKEBLASTDB_OMIT", ".nin"),
                                ("STUB_MAKEBLASTDB_EMPTY", ".nsq")):
            with self.subTest(env_name=env_name):
                self.reset()
                log, env = self._setup()
                env[env_name] = value
                self.write("reference/blastdb/stale.xx", "STALE\n")
                self.assert_run_fails("make_blast_db", env_extra=env)
                self.assert_no_path("reference/blastdb")
                self.assert_scratch_clean()

    def test_rerun_removes_stale_blastdb_files(self):
        log, env = self._setup()
        self.assert_run_ok("make_blast_db", env_extra=env)
        self.write("reference/blastdb/stale.xx", "STALE\n")
        self.assert_run_ok("make_blast_db", env_extra=env)
        self.assert_no_path("reference/blastdb/stale.xx")
        self.assertEqual(self.wd.read("reference/blastdb/genome.fa.nin"),
                         "NIN\t2\t14\n")

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        log, env = self._setup()
        self.write("reference/blastdb/genome.fa.nin", "STALE\n")
        shell = self.expand_shell("make_blast_db")
        mutated = self.remove_clear_line(shell, ["reference/blastdb"])
        env["STUB_MAKEBLASTDB_FAIL"] = "1"
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        self.assertEqual(self.wd.read("reference/blastdb/genome.fa.nin"), "STALE\n")

    def test_output_guard_mutation_publishes_missing_nin(self):
        log, env = self._setup()
        env["STUB_MAKEBLASTDB_OMIT"] = ".nin"
        shell = self.expand_shell("make_blast_db")
        mutated, removed = self.remove_guard_lines(shell, "make_blast_db")
        self.assertGreaterEqual(removed, 3)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assert_no_path("reference/blastdb/genome.fa.nin")
        self.assertTrue(self.wd.exists("reference/blastdb/genome.fa.nsq"))


# ---------------------------------------------------------------------------
# bandage / bandage_unicycler
# ---------------------------------------------------------------------------

class BandageTests(Phase2Base):
    CASES = (
        ("bandage", "assembly/spades/rnaviral/S1.assembly.gfa.gz",
         "assembly/spades/rnaviral/bandage"),
        ("bandage_unicycler", "assembly/unicycler/S1.assembly.gfa.gz",
         "assembly/unicycler/bandage"),
    )
    GFA = "H\tVN:Z:1.0\nS\t1\tACGT\nS\t2\tTTTT\nL\t1\t+\t2\t+\t0M\n"

    def _setup(self, rule, in_rel, outdir):
        self.py_stub("Bandage", BANDAGE_STUB)
        make_gz_text(self.wd.root / in_rel, self.GFA)
        env = self.setup_tmpdir()
        log = self.wd.root / f"{rule}.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def test_args_outputs_and_stale_replacement(self):
        for rule, in_rel, outdir in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, in_rel, outdir)
                for ext in ("png", "svg"):
                    self.write(f"{outdir}/S1.{ext}", "STALE\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(outputs, [f"{outdir}/S1.png", f"{outdir}/S1.svg"])
                self.assertEqual(self.wd.read(f"{outdir}/S1.svg"),
                                 "<svg>\n<desc>lines=4</desc>\n</svg>\n")
                self.assertEqual(
                    (self.wd.root / f"{outdir}/S1.png").read_bytes(),
                    b"\x89PNG\r\n\x1a\ngraph-lines=4\n")
                calls = [json.loads(line) for line in log.read_text().splitlines()]
                self.assertEqual(len(calls), 2)
                for call in calls:
                    args = call["args"]
                    self.assertEqual(args[0], "image")
                    self.assertEqual(args[1], "S1.assembly.gfa")
                    self.assertEqual(args[3:], ["--height", "1000"])
                    self.assertTrue(os.path.isabs(args[2]),
                                    "Bandage must write into scratch, not final")
                    self.assertNotEqual(os.path.realpath(os.path.dirname(args[2])),
                                        os.path.realpath(self.wd.root / outdir))
                self.assert_scratch_clean()

    def test_failure_and_partial_publish_clear_outputs(self):
        for rule, in_rel, outdir in self.CASES:
            for env_flag, expect_in in (
                ({"STUB_BANDAGE_FAIL": "1"}, None),
                ({"STUB_BANDAGE_FAIL_ON": ".svg"}, None),
                ({"STUB_BANDAGE_OMIT": ".png"}, "no PNG"),
                ({"STUB_BANDAGE_EMPTY": ".svg"}, "no SVG"),
            ):
                with self.subTest(rule=rule, flags=env_flag):
                    self.reset()
                    log, env = self._setup(rule, in_rel, outdir)
                    env.update(env_flag)
                    for ext in ("png", "svg"):
                        self.write(f"{outdir}/S1.{ext}", "STALE\n")
                    proc, _, _ = self.assert_run_fails(rule, env_extra=env)
                    if expect_in:
                        self.assertIn(expect_in, proc.stderr)
                    for ext in ("png", "svg"):
                        self.assert_no_path(f"{outdir}/S1.{ext}")
                    self.assert_scratch_clean()

    def test_invalid_or_empty_graph_fails_closed(self):
        for rule, in_rel, outdir in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, in_rel, outdir)
                make_gz_text(self.wd.root / in_rel, "")
                self.write(f"{outdir}/S1.png", "STALE\n")
                self.write(f"{outdir}/S1.svg", "STALE\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_no_path(f"{outdir}/S1.png")
                self.assert_no_path(f"{outdir}/S1.svg")
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, in_rel, outdir in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, in_rel, outdir)
                self.write(f"{outdir}/S1.png", "STALE\n")
                self.write(f"{outdir}/S1.svg", "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(
                    shell, [f"{outdir}/S1.png", f"{outdir}/S1.svg"])
                env["STUB_BANDAGE_FAIL"] = "1"
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                self.assertEqual(self.wd.read(f"{outdir}/S1.png"), "STALE\n")
                self.assertEqual(self.wd.read(f"{outdir}/S1.svg"), "STALE\n")

    def test_output_guard_mutation_accepts_empty_png(self):
        for rule, in_rel, outdir in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, in_rel, outdir)
                env["STUB_BANDAGE_EMPTY"] = ".png"
                shell = self.expand_shell(rule)
                mutated, removed = self.remove_guard_lines(shell, rule)
                self.assertGreaterEqual(removed, 2)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertTrue(self.wd.exists(f"{outdir}/S1.png"))
                self.assertEqual(self.wd.path(f"{outdir}/S1.png").stat().st_size, 0)


# ---------------------------------------------------------------------------
# quast_assembly / quast_assembly_unicycler / quast_assembly_minia
# ---------------------------------------------------------------------------

class QuastAssemblyTests(Phase2Base):
    CASES = (
        ("quast_assembly", "assembly/spades/rnaviral", ".scaffolds.fa.gz", True,
         "assembly/spades/rnaviral/quast.spades"),
        ("quast_assembly_unicycler", "assembly/unicycler", ".scaffolds.fa.gz", True,
         "assembly/unicycler/quast.unicycler"),
        ("quast_assembly_minia", "assembly/minia", ".contigs.fa", False,
         "assembly/minia/quast.minia"),
    )

    def assert_scratch_clean(self, rel=None):
        super().assert_scratch_clean(rel)
        if rel is None:
            # scratch now lives under TMPDIR, not a workdir .tmp directory
            self.assert_no_path(".tmp")

    def _setup(self, rule, indir, suffix, gz, outbase):
        self.py_stub("quast.py", QUAST_STUB)
        text1 = ">c1\nACGTACGT\n>c2\nTTTT\n"
        text2 = ">c1\nGGGGGG\n"
        p1 = self.wd.root / f"{indir}/S1{suffix}"
        p2 = self.wd.root / f"{indir}/S2{suffix}"
        if gz:
            make_gz_text(p1, text1)
            make_gz_text(p2, text2)
        else:
            self.write(f"{indir}/S1{suffix}", text1)
            self.write(f"{indir}/S2{suffix}", text2)
        self.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
        self.write("reference/genome.gff",
                   "##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n")
        env = self.setup_tmpdir()
        log = self.wd.root / f"{rule}.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def _report(self, gz):
        name1 = "S1.scaffolds.fa" if gz else "S1.contigs.fa"
        name2 = "S2.scaffolds.fa" if gz else "S2.contigs.fa"
        # S1: 2 contigs, 12 bases; S2: 1 contig, 6 bases
        return ("Assembly\t# contigs\tTotal length\n"
                f"{name1}\t2\t12\n{name2}\t1\t6\n")

    def _report_single_valid(self, gz):
        name1 = "S1.scaffolds.fa" if gz else "S1.contigs.fa"
        return ("Assembly\t# contigs\tTotal length\n"
                f"{name1}\t2\t12\n")

    def test_args_multi_input_report_and_stale_replace(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                self.write(f"{outbase}/old/stale.txt", "STALE\n")
                self.write(f"{outbase}.tsv", "STALE_TSV\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(outputs, [outbase, f"{outbase}.tsv"])
                self.assert_no_path(f"{outbase}/old/stale.txt")
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), self._report(gz))
                self.assertEqual(self.wd.read(f"{outbase}/report.tsv"), self._report(gz))
                self.assertTrue(self.wd.exists(f"{outbase}/report.html"))
                self.assertTrue(self.wd.exists(f"{outbase}/contigs_reports"))
                calls = [json.loads(line) for line in log.read_text().splitlines()]
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                outdir = args[args.index("--output-dir") + 1]
                self.assertNotEqual(os.path.realpath(outdir), os.path.realpath(self.wd.root / outbase))
                self.assertTrue(os.path.realpath(outdir).startswith(
                    os.path.realpath(self.wd.root)))
                self.assertEqual(args[args.index("-r") + 1], "reference/genome.fa")
                self.assertEqual(args[args.index("--features") + 1], "reference/genome.gff")
                self.assertEqual(args[args.index("--threads") + 1], "2")
                inputs = args[args.index("--threads") + 2:]
                self.assertEqual(len(inputs), 2)
                names = sorted(os.path.basename(x) for x in inputs)
                expect = (["S1.scaffolds.fa", "S2.scaffolds.fa"] if gz
                          else ["S1.contigs.fa", "S2.contigs.fa"])
                self.assertEqual(names, expect)
                self.assert_scratch_clean()

    def test_rerun_removes_stale_files_and_replaces_report(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                self.assert_run_ok(rule, env_extra=env)
                self.write(f"{outbase}/stale.extra", "STALE\n")
                self.write(f"{outbase}.tsv", "OLD\n")
                self.assert_run_ok(rule, env_extra=env)
                self.assert_no_path(f"{outbase}/stale.extra")
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), self._report(gz))
                self.assertEqual(self.wd.read(f"{outbase}/report.tsv"), self._report(gz))

    def test_failure_empty_and_bad_header_clear_outputs(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            for env_flag, msg in (
                ({"STUB_QUAST_FAIL": "1"}, None),
                ({"STUB_QUAST_FAIL_AFTER": "1"}, None),
                ({"STUB_QUAST_OMIT": "1"}, "no report.tsv"),
                ({"STUB_QUAST_EMPTY": "1"}, "no report.tsv"),
                ({"STUB_QUAST_NOHEADER": "1"}, "missing Assembly header"),
            ):
                with self.subTest(rule=rule, flags=env_flag):
                    self.reset()
                    log, env = self._setup(rule, indir, suffix, gz, outbase)
                    env.update(env_flag)
                    self.write(f"{outbase}/old/stale.txt", "STALE\n")
                    self.write(f"{outbase}.tsv", "STALE_TSV\n")
                    proc, _, _ = self.assert_run_fails(rule, env_extra=env)
                    if msg:
                        self.assertIn(msg, proc.stderr)
                    self.assert_no_path(outbase)
                    self.assert_no_path(f"{outbase}.tsv")
                    self.assert_scratch_clean()

    def test_missing_and_corrupt_inputs_fail_before_quast(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule, case="missing"):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                for s in ("S1", "S2"):
                    p = self.wd.root / f"{indir}/{s}{suffix}"
                    if p.exists():
                        p.unlink()
                self.write(f"{outbase}.tsv", "STALE_TSV\n")
                proc, _, _ = self.assert_run_fails(rule, env_extra=env)
                self.assertIn("no assembly", proc.stderr)
                self.assert_no_path(outbase)
                self.assert_no_path(f"{outbase}.tsv")
                self.assertFalse(log.exists(), "stub should not have been called")
                self.assert_scratch_clean()
            if gz:
                with self.subTest(rule=rule, case="corrupt_gzip"):
                    self.reset()
                    log, env = self._setup(rule, indir, suffix, gz, outbase)
                    bad = self.wd.root / f"{indir}/S1{suffix}"
                    bad.write_bytes(b"not gzip data")
                    self.write(f"{outbase}.tsv", "STALE_TSV\n")
                    self.assert_run_fails(rule, env_extra=env)
                    self.assert_no_path(outbase)
                    self.assert_no_path(f"{outbase}.tsv")
                    self.assertFalse(log.exists())
                    self.assert_scratch_clean()

    def test_single_empty_assembly_fails_after_quast(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                p1 = self.wd.root / f"{indir}/S1{suffix}"
                if gz:
                    make_gz_text(p1, "")
                else:
                    p1.write_text("")
                p2 = self.wd.root / f"{indir}/S2{suffix}"
                if p2.exists():
                    p2.unlink()
                self.write(f"{outbase}/old/stale.txt", "STALE\n")
                self.write(f"{outbase}.tsv", "STALE_TSV\n")
                self.assert_run_fails(rule, env_extra=env)
                self.assert_no_path(outbase)
                self.assert_no_path(f"{outbase}.tsv")
                self.assertTrue(log.exists(), "QUAST stub should be invoked")
                calls = [json.loads(line) for line in log.read_text().splitlines()]
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                inputs = args[args.index("--threads") + 2:]
                self.assertEqual(len(inputs), 1)
                self.assertTrue(inputs[0].endswith(
                    "S1.scaffolds.fa" if gz else "S1.contigs.fa"), inputs)
                self.assert_scratch_clean()

    def test_multi_sample_one_empty_publishes_only_valid_report(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                p2 = self.wd.root / f"{indir}/S2{suffix}"
                if gz:
                    make_gz_text(p2, "")
                else:
                    p2.write_text("")
                self.write(f"{outbase}/old/stale.txt", "STALE\n")
                self.write(f"{outbase}.tsv", "STALE_TSV\n")
                expected = self._report_single_valid(gz)
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(outputs, [outbase, f"{outbase}.tsv"])
                self.assert_no_path(f"{outbase}/old/stale.txt")
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), expected)
                self.assertEqual(self.wd.read(f"{outbase}/report.tsv"), expected)
                self.assertNotIn("S2", self.wd.read(f"{outbase}/report.tsv"))
                self.assertTrue(self.wd.exists(f"{outbase}/contigs_reports"))
                calls = [json.loads(line) for line in log.read_text().splitlines()]
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                inputs = args[args.index("--threads") + 2:]
                self.assertEqual(len(inputs), 2)
                names = sorted(os.path.basename(x) for x in inputs)
                expect = (["S1.scaffolds.fa", "S2.scaffolds.fa"] if gz
                          else ["S1.contigs.fa", "S2.contigs.fa"])
                self.assertEqual(names, expect)
                # Rerun: stale files nested in the published dir and stale TSV
                # must be replaced by the valid-only report.
                self.write(f"{outbase}/stale.extra", "STALE\n")
                self.write(f"{outbase}.tsv", "OLD\n")
                self.assert_run_ok(rule, env_extra=env)
                self.assert_no_path(f"{outbase}/stale.extra")
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), expected)
                self.assertEqual(self.wd.read(f"{outbase}/report.tsv"), expected)
                self.assert_scratch_clean()

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                self.write(f"{outbase}/old/stale.txt", "STALE\n")
                self.write(f"{outbase}.tsv", "STALE_TSV\n")
                shell = self.expand_shell(rule)
                line = 'rm -rf -- "$outdir" "$outtsv"\n'
                self.assertIn(line, shell)
                mutated = shell.replace(line, "", 1)
                env["STUB_QUAST_FAIL"] = "1"
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                self.assertTrue(self.wd.exists(f"{outbase}/old/stale.txt"))
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), "STALE_TSV\n")

    def test_header_guard_mutation_accepts_bad_report_header(self):
        for rule, indir, suffix, gz, outbase in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(rule, indir, suffix, gz, outbase)
                env["STUB_QUAST_NOHEADER"] = "1"
                shell = self.expand_shell(rule)
                lines = [l for l in shell.splitlines(keepends=True)
                         if "missing Assembly header" not in l]
                self.assertNotEqual("".join(lines), shell)
                mutated = "".join(lines)
                proc = self.run_custom_shell(mutated, env)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                self.assertEqual(self.wd.read(f"{outbase}.tsv"), "BadHeader\tx\n")


# ---------------------------------------------------------------------------
# abacas / abacas_unicycler / abacas_minia
# ---------------------------------------------------------------------------

class AbacasTests(Phase2Base):
    CASES = (
        ("abacas", "assembly/spades/rnaviral/S1.scaffolds.fa.gz", True,
         "assembly/spades/rnaviral/abacas", "S1.scaffolds.fa",
         "S1.scaffolds.fa", "{$wd}"),
        ("abacas_unicycler", "assembly/unicycler/S1.scaffolds.fa.gz", True,
         "assembly/unicycler/abacas", "S1.unicycler.scaffolds.fa",
         "S1.unicycler.scaffolds.fa", "{$wd}"),
        ("abacas_minia", "assembly/minia/S1.contigs.fa", False,
         "assembly/minia/abacas", None, "assembly/minia/S1.contigs.fa", "{$wd}"),
    )
    SEQ = ">c1\nACGTACGT\n>c2\nTTTT\n"
    OUT_NAMES = (
        "S1.abacas.bin", "S1.abacas.nucmer.delta",
        "S1.abacas.nucmer.filtered.delta", "S1.abacas.nucmer.tiling",
        "S1.abacas.unused.contigs.out",
    )

    def _setup(self, inp, gz):
        self.py_stub("abacas.pl", ABACAS_STUB)
        p = self.wd.root / inp
        if gz:
            make_gz_text(p, self.SEQ)
        else:
            self.write(inp, self.SEQ)
        self.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
        env = self.setup_tmpdir()
        log = self.wd.root / "abacas.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def _outputs(self, outdir):
        return [f"{outdir}/{n}" for n in self.OUT_NAMES]

    def test_args_sorted_bin_absolute_query_and_outputs(self):
        for rule, inp, gz, outdir, _, query_rel, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                for out in self._outputs(outdir):
                    self.write(out, "STALE\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(outputs, self._outputs(outdir))
                for out in outputs:
                    self.assertNotIn("STALE", self.wd.read(out), out)
                self.assertEqual(self.wd.read(outputs[0]),
                                 "c1\t0\t10\nc2\t10\t20\n")
                calls = [json.loads(line) for line in log.read_text().splitlines()]
                self.assertEqual(len(calls), 1)
                args = calls[0]["args"]
                query_arg = os.path.realpath(args[args.index("-q") + 1])
                if rule == "abacas_minia":
                    abs_query = str((self.wd.root / query_rel).resolve())
                    self.assertEqual(query_arg, os.path.realpath(abs_query))
                else:
                    # Decompressed query must live in the per-run TMPDIR
                    # scratch directory, never beside the inputs or in the
                    # workdir root, and the TMPDIR must be empty after EXIT.
                    self.assertTrue(query_arg.startswith(
                        os.path.realpath(self.tmpdir) + os.sep), query_arg)
                    self.assertEqual(os.path.basename(query_arg),
                                     os.path.basename(query_rel))
                    self.assertFalse((self.wd.root / query_rel).exists())
                    self.assertFalse((self.wd.root / os.path.basename(query_rel)).exists())
                    abs_query = query_arg
                delta = self.wd.read(outputs[1]).splitlines()
                self.assertEqual(delta[0].split(" ", 1)[0], "REF")
                self.assertEqual(os.path.realpath(delta[0].split(" ", 1)[1]),
                                 os.path.realpath(self.wd.root / "reference/genome.fa"))
                self.assertEqual(delta[1].split(" ", 1)[0], "QRY")
                self.assertEqual(os.path.realpath(delta[1].split(" ", 1)[1]),
                                 abs_query)
                filtered = self.wd.read(outputs[2]).splitlines()[0]
                self.assertEqual(os.path.realpath(filtered.split(" ", 1)[1]), abs_query)
                self.assertIn("TILING\t2", self.wd.read(outputs[3]))
                self.assertEqual(self.wd.read(outputs[4]), "unused\t0\n")
                self.assertEqual(os.path.realpath(args[args.index("-r") + 1]),
                                 os.path.realpath(self.wd.root / "reference/genome.fa"))
                self.assertEqual(query_arg, abs_query)
                self.assertEqual(args[args.index("-o") + 1], "S1.abacas")
                self.assertIn("-m", args)
                self.assertEqual(args[args.index("-p") + 1], "nucmer")
                self.assertNotEqual(os.path.realpath(calls[0]["cwd"]),
                                    os.path.realpath(self.wd.root / outdir))
                self.assertTrue(os.path.realpath(calls[0]["cwd"]).startswith(
                    os.path.realpath(self.wd.root)))
                self.assertEqual(sorted(p.name for p in (self.wd.root / outdir).iterdir()),
                                 sorted(self.OUT_NAMES))
                self.assert_scratch_clean()

    def test_empty_unused_contigs_is_accepted(self):
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                env["STUB_ABACAS_EMPTY_UNUSED"] = "1"
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(self.wd.path(outputs[4]).stat().st_size, 0)
                for out in outputs[:4]:
                    self.assertGreater(self.wd.path(out).stat().st_size, 0)

    def test_failure_partial_and_missing_outputs_clear_outputs(self):
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            for env_flag, needle in (
                ({"STUB_ABACAS_FAIL": "1"}, None),
                ({"STUB_ABACAS_FAIL_AFTER": "1"}, None),
                ({"STUB_ABACAS_OMIT": "S1.abacas.bin"}, None),
                ({"STUB_ABACAS_OMIT": "nucmer.tiling"}, "produced no"),
            ):
                with self.subTest(rule=rule, flags=env_flag):
                    self.reset()
                    log, env = self._setup(inp, gz)
                    env.update(env_flag)
                    for out in self._outputs(outdir):
                        self.write(out, "STALE\n")
                    proc, _, _ = self.assert_run_fails(rule, env_extra=env)
                    if needle:
                        self.assertIn(needle, proc.stderr)
                    for out in self._outputs(outdir):
                        self.assert_no_path(out)
                    leftovers = [p.name for p in (self.wd.root / outdir).iterdir()]
                    self.assertEqual(leftovers, [], f"scratch/published leftovers: {leftovers}")

    def test_empty_assembly_fails_before_abacas(self):
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                p = self.wd.root / inp
                if gz:
                    make_gz_text(p, "")
                else:
                    p.write_text("")
                for out in self._outputs(outdir):
                    self.write(out, "STALE\n")
                proc, _, _ = self.assert_run_fails(rule, env_extra=env)
                self.assertIn("empty assembly", proc.stderr)
                self.assertFalse(log.exists())
                for out in self._outputs(outdir):
                    self.assert_no_path(out)

    def test_rerun_replaces_outputs_without_scratch(self):
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                self.assert_run_ok(rule, env_extra=env)
                self.write(f"{outdir}/S1.abacas.bin", "OLD\n")
                self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(self.wd.read(f"{outdir}/S1.abacas.bin"),
                                 "c1\t0\t10\nc2\t10\t20\n")
                leftovers = [p.name for p in (self.wd.root / outdir).iterdir()]
                self.assertEqual(sorted(leftovers), sorted(self.OUT_NAMES))

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                for out in self._outputs(outdir):
                    self.write(out, "STALE\n")
                shell = self.expand_shell(rule)
                mutated = self.remove_clear_line(
                    shell, [f"{outdir}/{name}" for name in self.OUT_NAMES])
                env["STUB_ABACAS_FAIL"] = "1"
                proc = self.run_custom_shell(mutated, env)
                self.assertNotEqual(proc.returncode, 0)
                for out in self._outputs(outdir):
                    self.assertEqual(self.wd.read(out), "STALE\n")

    def test_empty_bin_is_accepted(self):
        # Real abacas.pl writes a zero-byte .abacas.bin when the assembly
        # needs no gaps (single contig; observed in the bench live run), so an
        # empty bin must succeed and replace stale outputs.  (Regression:
        # a fail-closed `[ -s .bin ]` guard broke the viralrecon live run.)
        for rule, inp, gz, outdir, _, _, _ in self.CASES:
            with self.subTest(rule=rule):
                self.reset()
                log, env = self._setup(inp, gz)
                env["STUB_ABACAS_EMPTY_BIN"] = "1"
                for out in self._outputs(outdir):
                    self.write(out, "STALE\n")
                proc, _, outputs = self.assert_run_ok(rule, env_extra=env)
                self.assertEqual(outputs, self._outputs(outdir))
                self.assertEqual(self.wd.path(outputs[0]).stat().st_size, 0)
                self.assertEqual(self.wd.read(outputs[4]), "unused\t0\n")
                for out in self._outputs(outdir)[1:]:
                    self.assertGreater(self.wd.path(out).stat().st_size, 0, out)
                    self.assertNotIn("STALE", self.wd.read(out), out)
                leftovers = [p.name for p in (self.wd.root / outdir).iterdir()]
                self.assertEqual(sorted(leftovers), sorted(self.OUT_NAMES))
                self.assert_scratch_clean()


# ---------------------------------------------------------------------------
# plot_base_density
# ---------------------------------------------------------------------------

class PlotBaseDensityTests(Phase2Base):
    DIR = "variants/ivar/consensus/bcftools"
    FASTA = f"{DIR}/S1.consensus.fa"
    SEQ = "AACCGGTTAACCCCGGGGNN"
    PREFIX = f"{DIR}/base_qc/S1.consensus"
    OUTS = [
        f"{PREFIX}.base_counts.tsv",
        f"{PREFIX}.base_counts.pdf",
        f"{PREFIX}.N_run.tsv",
        f"{PREFIX}.ACTG_density.pdf",
    ]

    def _setup(self):
        self.py_stub("Rscript", RSCRIPT_BASE_DENSITY_STUB)
        self.write(self.FASTA, f">S1\n{self.SEQ}\n")
        env = self.setup_tmpdir()
        log = self.wd.root / "rscript.log"
        env["STUB_ARGS_LOG"] = str(log)
        return log, env

    def test_args_numeric_counts_n_runs_and_stale_replace(self):
        log, env = self._setup()
        for out in self.OUTS:
            self.write(out, "STALE\n")
        proc, _, outputs = self.assert_run_ok("plot_base_density", env_extra=env)
        self.assertEqual(outputs, self.OUTS)
        self.assertEqual(
            self.wd.read(self.OUTS[0]),
            "base\tfreq\tperc\n"
            "A\t4\t20\n"
            "C\t6\t30\n"
            "T\t2\t10\n"
            "G\t6\t30\n"
            "N\t2\t10\n",
        )
        self.assertEqual(self.wd.read(self.OUTS[1]), "%PDF-1.4 base counts\n")
        self.assertEqual(self.wd.read(self.OUTS[2]), "start\twidth\n19\t2\n")
        self.assertEqual(self.wd.read(self.OUTS[3]), "%PDF-1.4 actg density\n")
        calls = [json.loads(line) for line in log.read_text().splitlines()]
        self.assertEqual(len(calls), 1)
        args = calls[0]["args"]
        self.assertEqual(args[args.index("--fasta_files") + 1], self.FASTA)
        self.assertEqual(args[args.index("--prefixes") + 1], "S1.consensus")
        outdir = args[args.index("--output_dir") + 1]
        self.assertNotEqual(os.path.realpath(outdir),
                            os.path.realpath(self.wd.root / f"{self.DIR}/base_qc"))
        self.assertTrue(os.path.realpath(outdir).startswith(
            os.path.realpath(self.wd.root)))
        self.assert_scratch_clean()

    def test_no_n_bases_emits_header_only_n_run_table(self):
        log, env = self._setup()
        self.write(self.FASTA, ">S1\nAACCGGTT\n")
        proc, _, outputs = self.assert_run_ok("plot_base_density", env_extra=env)
        self.assertEqual(self.wd.read(self.OUTS[2]), "start\twidth\n")
        self.assertIn("A\t2\t25\n", self.wd.read(self.OUTS[0]))

    def test_failure_empty_missing_and_bad_header_fail_closed(self):
        for env_flag, needle in (
            ({"STUB_RSCRIPT_FAIL": "1"}, None),
            ({"STUB_RSCRIPT_OMIT": ".ACTG_density.pdf"}, "missing/empty"),
            ({"STUB_RSCRIPT_EMPTY": ".base_counts.pdf"}, "missing/empty"),
            ({"STUB_RSCRIPT_BADHEADER": "base_counts.tsv"}, "missing base header"),
            ({"STUB_RSCRIPT_BADHEADER": "N_run.tsv"}, "missing start header"),
        ):
            with self.subTest(flags=env_flag):
                self.reset()
                log, env = self._setup()
                env.update(env_flag)
                for out in self.OUTS:
                    self.write(out, "STALE\n")
                proc, _, _ = self.assert_run_fails("plot_base_density", env_extra=env)
                if needle:
                    self.assertIn(needle, proc.stderr)
                for out in self.OUTS:
                    self.assert_no_path(out)
                self.assert_scratch_clean()

    def test_rerun_replaces_stale_declared_outputs(self):
        log, env = self._setup()
        self.assert_run_ok("plot_base_density", env_extra=env)
        self.write(self.OUTS[0], "OLD\n")
        self.write(self.OUTS[2], "OLD\n")
        self.assert_run_ok("plot_base_density", env_extra=env)
        self.assertEqual(self.wd.read(self.OUTS[0]).splitlines()[1], "A\t4\t20")
        self.assertEqual(self.wd.read(self.OUTS[2]), "start\twidth\n19\t2\n")

    def test_stale_clear_mutation_leaves_stale_on_failure(self):
        log, env = self._setup()
        for out in self.OUTS:
            self.write(out, "STALE\n")
        shell = self.expand_shell("plot_base_density")
        mutated = self.remove_clear_line(shell, self.OUTS)
        env["STUB_RSCRIPT_FAIL"] = "1"
        proc = self.run_custom_shell(mutated, env)
        self.assertNotEqual(proc.returncode, 0)
        for out in self.OUTS:
            self.assertEqual(self.wd.read(out), "STALE\n")

    def test_output_guard_mutation_accepts_empty_pdf(self):
        log, env = self._setup()
        env["STUB_RSCRIPT_EMPTY"] = ".base_counts.pdf"
        shell = self.expand_shell("plot_base_density")
        mutated, removed = self.remove_guard_lines(shell, "plot_base_density")
        self.assertGreaterEqual(removed, 3)
        proc = self.run_custom_shell(mutated, env)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(self.wd.exists(self.OUTS[1]))
        self.assertEqual(self.wd.path(self.OUTS[1]).stat().st_size, 0)


if __name__ == "__main__":
    import unittest
    unittest.main()
