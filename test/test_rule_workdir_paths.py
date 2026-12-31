"""Executed absolute/relative workdir path tests for the ``$wd/`` sweep.

Covers every rule changed by the ``$wd/{...}`` bug-class fix:
get_nextclade_dataset, quast_consensus, bandage(+unicycler),
blast_assembly(+unicycler/minia), quast_assembly(+unicycler/minia),
abacas(+unicycler/minia), plasmidid(+unicycler/minia), and the two nanopore
plot_mosdepth rules.

Each rule is executed through the real shell with deterministic stubs for:
relative paths, absolute input paths, absolute output paths containing
spaces, stale-output clearing on injected failure, missing-input fail-closed,
scratch cleanup, a mutation reverting the path fix to ``$wd/<abs>``, and a
mutation disabling the input-inside-output clear guard.
"""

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

from rule_harness import RuleWorkdir
from test_rule_branch_coverage_phase2 import (
    ABACAS_STUB,
    BANDAGE_STUB,
    QUAST_STUB,
    make_gz_text,
)
from test_audit_g2_strict import BLAST_STUB, PLASMID_STUB
from test_audit_g2 import (
    AMPLICON_BED_ROWS,
    GENOME_BED_ROWS,
    NEXTCLADE_STUB,
    RSCRIPT_STUB,
)

PY = sys.executable

RULES = (
    "get_nextclade_dataset",
    "quast_consensus",
    "bandage",
    "bandage_unicycler",
    "blast_assembly",
    "blast_assembly_unicycler",
    "blast_assembly_minia",
    "quast_assembly",
    "quast_assembly_unicycler",
    "quast_assembly_minia",
    "abacas",
    "abacas_unicycler",
    "abacas_minia",
    "plasmidid",
    "plasmidid_unicycler",
    "plasmidid_minia",
    "plot_mosdepth_genome_nanopore",
    "plot_mosdepth_amplicon_nanopore",
)

DIR_OUTPUT_INDEXES = {
    "get_nextclade_dataset": {0},
    "quast_consensus": {0},
    "quast_assembly": {0},
    "quast_assembly_unicycler": {0},
    "quast_assembly_minia": {0},
    "plasmidid": {0},
    "plasmidid_unicycler": {0},
    "plasmidid_minia": {0},
    "plot_mosdepth_genome_nanopore": {0},
    "plot_mosdepth_amplicon_nanopore": {1},
}


def gz_file(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


def write_fastq_gz(path, reads=20):
    gz_file(path, "@r\nACGTACGT\n+\nIIIIIIII\n" * reads)


def _seed_nextclade(wd):
    wd.write("reference/genome.fa", ">chr1\nACGTACGT\n")


def _seed_quast_consensus(wd):
    wd.write("variants/ivar/consensus/bcftools/S1.consensus.fa",
             ">S1\nACGTACGT\n")
    wd.write("reference/genome.fa", ">chr1\nACGTACGT\n")
    wd.write("reference/genome.gff",
             "##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n")


def _seed_bandage(sub):
    def seed(wd):
        gz_file(wd.root / f"assembly/{sub}/S1.assembly.gfa.gz",
                "H\tVN:Z:1.0\nS\t1\tACGT\n")
    return seed


def _seed_blast(sub, gz):
    def seed(wd):
        if gz:
            rel = f"assembly/{sub}/S1.scaffolds.fa.gz"
            gz_file(wd.root / rel, ">c1\nACGTACGTACGT\n")
        else:
            rel = f"assembly/{sub}/S1.contigs.fa"
            wd.write(rel, ">c1\nACGTACGTACGT\n")
        wd.write("reference/blastdb/genome.fa.nin", "DB")
        wd.write("reference/blastdb/genome.fa.nsq", "DB")
        wd.write("reference/blastdb/genome.fa.nhr", "DB")
    return seed


def _seed_quast_assembly(sub, suffix, gz):
    def seed(wd):
        for sample in ("S1", "S2"):
            rel = f"assembly/{sub}/{sample}{suffix}"
            text = f">{sample}_c1\nACGTACGT\n"
            if gz:
                gz_file(wd.root / rel, text)
            else:
                wd.write(rel, text)
        wd.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
        wd.write("reference/genome.gff",
                 "##gff-version 3\nchr1\tx\tgene\t1\t10\t.\t+\t.\tID=g1\n")
    return seed


def _seed_abacas(sub, gz):
    def seed(wd):
        rel = f"assembly/{sub}/S1.scaffolds.fa.gz"
        text = ">c1\nACGTACGT\n>c2\nTTTT\n"
        if gz:
            gz_file(wd.root / rel, text)
        else:
            wd.write(f"assembly/{sub}/S1.contigs.fa", text)
        wd.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
    return seed


def _seed_plasmidid(sub, gz):
    def seed(wd):
        text = ">c1\nACGTACGTACGT\n"
        if gz:
            gz_file(wd.root / f"assembly/{sub}/S1.scaffolds.fa.gz", text)
        else:
            wd.write(f"assembly/{sub}/S1.contigs.fa", text)
        wd.write("reference/genome.fa", ">chr1\nACGTACGTAC\n")
    return seed


def _seed_plot(suffix, rows):
    def seed(wd):
        gz_file(wd.root / f"variants/mosdepth/S1.{suffix}.regions.bed.gz", rows)
        wd.write(
            "variants/bowtie2/samtools_stats/S1.mapped.sorted.bam.flagstat",
            "5000 + 0 mapped (100.00% : N/A)\n")
        write_fastq_gz(wd.root / "fastq/S1.fastq.gz")
    return seed


CASE_SPECS = {
    "get_nextclade_dataset": {
        "stubs": [("nextclade", NEXTCLADE_STUB)],
        "seed": _seed_nextclade,
        "inputs": {0: ["reference/genome.fa"]},
        "failure_env": {"STUB_NEXTCLADE_FAIL": "1"},
    },
    "quast_consensus": {
        "stubs": [("quast.py", QUAST_STUB)],
        "seed": _seed_quast_consensus,
        "inputs": {
            0: ["variants/ivar/consensus/bcftools/S1.consensus.fa"],
            1: ["reference/genome.fa"],
            2: ["reference/genome.gff"],
        },
        "failure_env": {"STUB_QUAST_FAIL": "1"},
    },
    "bandage": {
        "stubs": [("Bandage", BANDAGE_STUB)],
        "seed": _seed_bandage("spades/rnaviral"),
        "inputs": {0: ["assembly/spades/rnaviral/S1.assembly.gfa.gz"]},
        "failure_env": {"STUB_BANDAGE_FAIL": "1"},
    },
    "bandage_unicycler": {
        "stubs": [("Bandage", BANDAGE_STUB)],
        "seed": _seed_bandage("unicycler"),
        "inputs": {0: ["assembly/unicycler/S1.assembly.gfa.gz"]},
        "failure_env": {"STUB_BANDAGE_FAIL": "1"},
    },
    "blast_assembly": {
        "stubs": [("blastn", BLAST_STUB)],
        "seed": _seed_blast("spades/rnaviral", True),
        "inputs": {
            0: ["assembly/spades/rnaviral/S1.scaffolds.fa.gz"],
            4: ["scripts/blast_outfmt6_header.txt"],
            5: ["scripts/blast_filtered_outfmt6_header.txt"],
        },
        "failure_env": {"STUB_BLAST_FAIL": "1"},
    },
    "blast_assembly_unicycler": {
        "stubs": [("blastn", BLAST_STUB)],
        "seed": _seed_blast("unicycler", True),
        "inputs": {
            0: ["assembly/unicycler/S1.scaffolds.fa.gz"],
            4: ["scripts/blast_outfmt6_header.txt"],
            5: ["scripts/blast_filtered_outfmt6_header.txt"],
        },
        "failure_env": {"STUB_BLAST_FAIL": "1"},
    },
    "blast_assembly_minia": {
        "stubs": [("blastn", BLAST_STUB)],
        "seed": _seed_blast("minia", False),
        "inputs": {
            0: ["assembly/minia/S1.contigs.fa"],
            4: ["scripts/blast_outfmt6_header.txt"],
            5: ["scripts/blast_filtered_outfmt6_header.txt"],
        },
        "failure_env": {"STUB_BLAST_FAIL": "1"},
    },
    "quast_assembly": {
        "stubs": [("quast.py", QUAST_STUB)],
        "seed": _seed_quast_assembly("spades/rnaviral", ".scaffolds.fa.gz", True),
        "inputs": {
            0: [
                "assembly/spades/rnaviral/S1.scaffolds.fa.gz",
                "assembly/spades/rnaviral/S2.scaffolds.fa.gz",
            ],
            1: ["reference/genome.fa"],
            2: ["reference/genome.gff"],
        },
        "failure_env": {"STUB_QUAST_FAIL": "1"},
    },
    "quast_assembly_unicycler": {
        "stubs": [("quast.py", QUAST_STUB)],
        "seed": _seed_quast_assembly("unicycler", ".scaffolds.fa.gz", True),
        "inputs": {
            0: [
                "assembly/unicycler/S1.scaffolds.fa.gz",
                "assembly/unicycler/S2.scaffolds.fa.gz",
            ],
            1: ["reference/genome.fa"],
            2: ["reference/genome.gff"],
        },
        "failure_env": {"STUB_QUAST_FAIL": "1"},
    },
    "quast_assembly_minia": {
        "stubs": [("quast.py", QUAST_STUB)],
        "seed": _seed_quast_assembly("minia", ".contigs.fa", False),
        "inputs": {
            0: [
                "assembly/minia/S1.contigs.fa",
                "assembly/minia/S2.contigs.fa",
            ],
            1: ["reference/genome.fa"],
            2: ["reference/genome.gff"],
        },
        "failure_env": {"STUB_QUAST_FAIL": "1"},
    },
    "abacas": {
        "stubs": [("abacas.pl", ABACAS_STUB)],
        "seed": _seed_abacas("spades/rnaviral", True),
        "inputs": {
            0: ["assembly/spades/rnaviral/S1.scaffolds.fa.gz"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_ABACAS_FAIL": "1"},
    },
    "abacas_unicycler": {
        "stubs": [("abacas.pl", ABACAS_STUB)],
        "seed": _seed_abacas("unicycler", True),
        "inputs": {
            0: ["assembly/unicycler/S1.scaffolds.fa.gz"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_ABACAS_FAIL": "1"},
    },
    "abacas_minia": {
        "stubs": [("abacas.pl", ABACAS_STUB)],
        "seed": _seed_abacas("minia", False),
        "inputs": {
            0: ["assembly/minia/S1.contigs.fa"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_ABACAS_FAIL": "1"},
    },
    "plasmidid": {
        "stubs": [("plasmidID", PLASMID_STUB)],
        "seed": _seed_plasmidid("spades/rnaviral", True),
        "inputs": {
            0: ["assembly/spades/rnaviral/S1.scaffolds.fa.gz"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_PLASMID_FAIL": "1"},
    },
    "plasmidid_unicycler": {
        "stubs": [("plasmidID", PLASMID_STUB)],
        "seed": _seed_plasmidid("unicycler", True),
        "inputs": {
            0: ["assembly/unicycler/S1.scaffolds.fa.gz"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_PLASMID_FAIL": "1"},
    },
    "plasmidid_minia": {
        "stubs": [("plasmidID", PLASMID_STUB)],
        "seed": _seed_plasmidid("minia", False),
        "inputs": {
            0: ["assembly/minia/S1.contigs.fa"],
            1: ["reference/genome.fa"],
        },
        "failure_env": {"STUB_PLASMID_FAIL": "1"},
    },
    "plot_mosdepth_genome_nanopore": {
        "stubs": [("Rscript", RSCRIPT_STUB)],
        "seed": _seed_plot("reference", GENOME_BED_ROWS),
        "inputs": {
            0: ["variants/mosdepth/S1.reference.regions.bed.gz"],
            1: ["scripts/plot_mosdepth_regions.r"],
        },
        "failure_env": {"STUB_RSCRIPT_MODE": "fail"},
    },
    "plot_mosdepth_amplicon_nanopore": {
        "stubs": [("Rscript", RSCRIPT_STUB)],
        "seed": _seed_plot("amplicon", AMPLICON_BED_ROWS),
        "inputs": {
            0: ["variants/mosdepth/S1.amplicon.regions.bed.gz"],
            1: ["scripts/plot_mosdepth_regions.r"],
        },
        "failure_env": {"STUB_RSCRIPT_MODE": "fail"},
    },
}


class WorkdirPathSweepBase(unittest.TestCase):
    def make_env(self, rule):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        wd = RuleWorkdir(root / "wd")
        for name, body in CASE_SPECS[rule]["stubs"]:
            wd.write_stub(name, body, interpreter=PY)
        CASE_SPECS[rule]["seed"](wd)
        tmpdir = root / "tmp"
        tmpdir.mkdir()
        env = {"TMPDIR": str(tmpdir)}
        return root, wd, tmpdir, env

    def run_rule(self, wd, rule, env, **kwargs):
        return wd.run_rule(rule, env_extra=env, **kwargs)

    def run_custom(self, wd, shell, env_extra=None):
        script = wd.root / "_mutated_workdir_path.sh"
        script.write_text(shell)
        env = wd.env.copy()
        env.update(env_extra or {})
        return subprocess.run(
            ["bash", str(script)], cwd=wd.root, env=env,
            capture_output=True, text=True, timeout=120)

    @staticmethod
    def abs_targets(wd, outputs):
        return [str(Path(o) if os.path.isabs(o) else wd.root / o) for o in outputs]

    def absolute_inputs(self, root, wd, rule):
        override = {}
        abs_root = root / "abs_input"
        for idx, rels in CASE_SPECS[rule]["inputs"].items():
            copied = []
            for j, rel in enumerate(rels):
                src = wd.root / rel
                self.assertTrue(src.exists(), f"{rule}: seed missing {rel}")
                dst = abs_root / f"in{idx}_{j}" / Path(rel).name
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, dst)
                copied.append(str(dst))
                src.unlink()
            override[idx] = copied
        return override

    def absolute_outputs(self, root, wd, rule, tag="abs out"):
        defaults = wd.expand(rule)[2]
        out_root = root / tag
        override = {}
        for idx, rel in enumerate(defaults):
            override[idx] = str(out_root / Path(rel).name)
        return override, [override[i] for i in range(len(defaults))]

    def assert_scratch_clean(self, tmpdir):
        self.assertEqual(list(tmpdir.iterdir()), [],
                         f"scratch leftover under {tmpdir}")

    def check_success(self, wd, rule, outputs):
        targets = self.abs_targets(wd, outputs)
        for out in targets:
            p = Path(out)
            self.assertTrue(p.exists(), f"{rule}: missing output {out}")
            if p.is_dir():
                self.assertTrue(any(p.rglob("*")),
                                f"{rule}: empty output dir {out}")
            else:
                self.assertGreater(p.stat().st_size, 0,
                                   f"{rule}: empty output {out}")
        if rule in ("bandage", "bandage_unicycler"):
            self.assertTrue(Path(targets[0]).read_bytes().startswith(
                b"\x89PNG\r\n\x1a\n"))
            self.assertIn("<svg>", Path(targets[1]).read_text())
        elif rule.startswith("blast_assembly"):
            first = Path(targets[0]).read_text().splitlines()
            self.assertTrue(first[0].startswith("stitle\tstaxids"), first[:1])
            self.assertIn("\nc1\t", "\n" + Path(targets[0]).read_text())
            self.assertIn("\nc1\t", "\n" + Path(targets[1]).read_text())
        elif rule == "quast_consensus":
            report = Path(targets[0]) / "report.tsv"
            self.assertIn("Assembly", report.read_text())
            self.assertIn("Assembly", Path(targets[1]).read_text())
        elif rule.startswith("quast_assembly"):
            report = Path(targets[0]) / "report.tsv"
            self.assertIn("Assembly", report.read_text())
            self.assertIn("Assembly", Path(targets[1]).read_text())
        elif rule.startswith("abacas"):
            self.assertEqual(Path(targets[0]).read_text(),
                             "c1\t0\t10\nc2\t10\t20\n")
            delta = Path(targets[1]).read_text()
            self.assertIn("REF ", delta)
            self.assertIn("QRY ", delta)
            self.assertEqual(Path(targets[4]).read_text(), "unused\t0\n")
        elif rule.startswith("plasmidid"):
            self.assertTrue((Path(targets[0]) / "plasmid.fa").exists())
        elif rule == "get_nextclade_dataset":
            self.assertTrue((Path(targets[0]) / "genome.fasta").exists())
        elif rule == "plot_mosdepth_genome_nanopore":
            cov = Path(targets[0]) / "all_samples.reference.coverage.tsv"
            self.assertTrue(cov.exists())
            text = cov.read_text()
            self.assertGreaterEqual(len(text.splitlines()), 2)
            self.assertIn("S1", text)
        elif rule == "plot_mosdepth_amplicon_nanopore":
            mqc = Path(targets[0]).read_text()
            self.assertIn("sample\tamp1\tamp2", mqc)
            self.assertIn("S1", mqc)
            cov = Path(targets[1]) / "all_samples.amplicon.coverage.tsv"
            self.assertTrue(cov.exists())
            self.assertGreaterEqual(len(cov.read_text().splitlines()), 2)

    def mark_stale(self, wd, rule, outputs):
        defaults = wd.expand(rule)[2]
        dirs = DIR_OUTPUT_INDEXES.get(rule, set())
        for idx, target in enumerate(self.abs_targets(wd, outputs)):
            p = Path(target)
            if idx in dirs:
                p.mkdir(parents=True, exist_ok=True)
                (p / "stale.txt").write_text("STALE\n")
            else:
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text("STALE\n")
        return defaults

    def missing_input_override(self, root, rule):
        if rule == "plot_mosdepth_genome_nanopore":
            missing = root / "missing" / "S1.reference.regions.bed.gz"
        elif rule == "plot_mosdepth_amplicon_nanopore":
            missing = root / "missing" / "S1.amplicon.regions.bed.gz"
        else:
            missing = root / "missing" / "does_not_exist"
        return {0: [str(missing)]}

    def guard_input(self, wd, rule, outputs):
        targets = self.abs_targets(wd, outputs)
        out0 = Path(targets[0])
        if rule == "get_nextclade_dataset":
            return out0 / "genome.fa"
        if rule == "quast_consensus":
            return out0 / "S1.consensus.fa"
        if rule in ("quast_assembly", "quast_assembly_unicycler"):
            return out0 / "S1.scaffolds.fa.gz"
        if rule == "quast_assembly_minia":
            return out0 / "S1.contigs.fa"
        if rule in ("plasmidid", "plasmidid_unicycler"):
            return out0 / "S1.scaffolds.fa.gz"
        if rule == "plasmidid_minia":
            return out0 / "S1.contigs.fa"
        if rule == "plot_mosdepth_genome_nanopore":
            return out0 / "S1.reference.regions.bed.gz"
        if rule == "plot_mosdepth_amplicon_nanopore":
            return Path(targets[1]) / "S1.amplicon.regions.bed.gz"
        return out0

    def prepare_guard_path(self, wd, rule, path):
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        if rule == "plot_mosdepth_genome_nanopore":
            gz_file(p, GENOME_BED_ROWS)
        elif rule == "plot_mosdepth_amplicon_nanopore":
            gz_file(p, AMPLICON_BED_ROWS)
        elif p.name.endswith(".gz"):
            gz_file(p, ">c1\nACGT\n")
        else:
            p.write_text(">c1\nACGT\n")


class WorkdirPathSweepTests(WorkdirPathSweepBase):
    def test_relative_paths_succeed_and_scratch_is_clean(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                _, wd, tmpdir, env = self.make_env(rule)
                proc, _, outputs = self.run_rule(wd, rule, env)
                self.assertEqual(proc.returncode, 0,
                                 f"{rule}\n{proc.stderr}")
                self.check_success(wd, rule, outputs)
                self.assert_scratch_clean(tmpdir)

    def test_absolute_input_paths_succeed(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                override = self.absolute_inputs(root, wd, rule)
                proc, _, outputs = self.run_rule(
                    wd, rule, env, input_override=override)
                self.assertEqual(proc.returncode, 0,
                                 f"{rule}\n{proc.stderr}")
                self.check_success(wd, rule, outputs)
                self.assert_scratch_clean(tmpdir)

    def test_absolute_output_paths_with_spaces_and_stale_clear(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                out_override, abs_outputs = self.absolute_outputs(
                    root, wd, rule, tag="abs output with spaces")
                self.mark_stale(wd, rule, abs_outputs)
                proc, _, outputs = self.run_rule(
                    wd, rule, env, output_override=out_override)
                self.assertEqual(proc.returncode, 0,
                                 f"{rule}\n{proc.stderr}")
                self.check_success(wd, rule, outputs)
                out0 = Path(abs_outputs[0])
                if out0.is_dir():
                    self.assertFalse((out0 / "stale.txt").exists(), rule)
                else:
                    self.assertNotEqual(out0.read_bytes(), b"STALE\n", rule)
                self.assert_scratch_clean(tmpdir)

    def test_stale_outputs_cleared_on_failure_injection(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                defaults = wd.expand(rule)[2]
                self.mark_stale(wd, rule, defaults)
                env = dict(env)
                env.update(CASE_SPECS[rule]["failure_env"])
                proc, _, outputs = self.run_rule(wd, rule, env)
                self.assertNotEqual(proc.returncode, 0,
                                    f"{rule}: failure injection unexpectedly passed")
                for out in self.abs_targets(wd, outputs):
                    self.assertFalse(Path(out).exists(),
                                     f"{rule}: stale output survived failure: {out}")
                self.assert_scratch_clean(tmpdir)

    def test_missing_input_fails_closed(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                defaults = wd.expand(rule)[2]
                self.mark_stale(wd, rule, defaults)
                missing = self.missing_input_override(root, rule)
                proc, _, outputs = self.run_rule(
                    wd, rule, env, input_override=missing)
                self.assertNotEqual(proc.returncode, 0,
                                    f"{rule}: missing input unexpectedly passed")
                for out in self.abs_targets(wd, outputs):
                    self.assertFalse(Path(out).exists(),
                                     f"{rule}: output published for missing input: {out}")
                self.assert_scratch_clean(tmpdir)

    def test_reverting_wd_prefix_mutation_breaks_absolute_outputs(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                # Fixed shell succeeds with absolute outputs.
                fixed_override, fixed_outputs = self.absolute_outputs(
                    root, wd, rule, tag="abs out fixed")
                proc, _, outputs = self.run_rule(
                    wd, rule, env, output_override=fixed_override)
                self.assertEqual(proc.returncode, 0,
                                 f"{rule}\n{proc.stderr}")
                self.check_success(wd, rule, outputs)
                # Revert the first absolute output occurrence to "$wd/<abs>".
                mut_override, mut_outputs = self.absolute_outputs(
                    root, wd, rule, tag="abs out mutation")
                shell, _inputs, mut_outs, _cfg = wd.expand(
                    rule, output_override=mut_override)
                target = mut_outs[0]
                needle = f'"{target}"'
                self.assertIn(needle, shell, rule)
                mutated = shell.replace(needle, f'"$wd/{target}"')
                self.assertNotEqual(mutated, shell, rule)
                proc = self.run_custom(wd, mutated, env)
                self.assertFalse(
                    Path(target).exists(),
                    f"{rule}: reverted $wd/ prefix still published {target}")
                self.assert_scratch_clean(tmpdir)

    def test_clear_guard_refuses_input_inside_output_and_mutation_disables(self):
        for rule in RULES:
            with self.subTest(rule=rule):
                root, wd, tmpdir, env = self.make_env(rule)
                defaults = wd.expand(rule)[2]
                outputs = [str(wd.root.resolve() / d) for d in defaults]
                guard_path = self.guard_input(wd, rule, outputs)
                self.prepare_guard_path(wd, rule, guard_path)
                override = {0: [str(guard_path)]}
                # Fixed shell refuses to clear an output containing the input.
                proc, _, outs = self.run_rule(
                    wd, rule, env, input_override=override)
                self.assertNotEqual(proc.returncode, 0,
                                    f"{rule}: guard did not refuse")
                self.assertIn("refusing to clear output", proc.stderr, rule)
                self.assertTrue(Path(guard_path).exists(),
                                f"{rule}: guard path was removed")
                # Disabling the guard makes the same run delete the input path.
                shell, _inputs, _mouts, _cfg = wd.expand(
                    rule, input_override=override)
                mutated = shell.replace(
                    "assert_not_input() {\n",
                    "assert_not_input() {\n    return 0\n", 1)
                self.assertNotEqual(mutated, shell, rule)
                self.run_custom(wd, mutated, env)
                self.assertFalse(
                    Path(guard_path).exists(),
                    f"{rule}: guard-disabled mutation did not clear {guard_path}")
                self.assert_scratch_clean(tmpdir)


if __name__ == "__main__":
    unittest.main()
