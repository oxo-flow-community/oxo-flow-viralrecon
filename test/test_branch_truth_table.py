"""Branch truth-table tests: config matrix vs independent intended gating.

The config matrix compares every rule's static planned run/skip state against
an independent model of the intended upstream-equivalent gating logic (not a
re-evaluation of the workflow's ``when`` expression strings).  The workflow
``when`` strings are parsed into Python expressions with runtime reader atoms
(reads_count/regex_extract over per-sample outputs) deferred as satisfiable;
the model ignores only those runtime clauses and still checks every static
gate: platform, protocol, skip flags, callers, databases, assemblers, and
annotation/ends-gz inputs.  A real ``oxo-flow dry-run`` spot-check on a
combined multi-gate configuration compares the engine plan with both the
independent model and the parsed-when evaluator.

Gate-removal mutation self-tests flip each rule's gate in the static model and
run the engine on a mutated workflow with ``snpeff_ann`` made unconditional;
the comparisons must detect each mismatch.
"""

import os
import re
import subprocess
import tempfile
import tomllib
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MAIN = REPO / "main.oxoflow"
OXO = os.environ.get("OXO", "oxo-flow")

with open(MAIN, "rb") as _fh:
    WORKFLOW = tomllib.load(_fh)
RULES = {rule["name"]: rule for rule in WORKFLOW["rules"]}


# Independent defaults for every config key that gates a rule.  Kept separate
# from main.oxoflow so a default drift is caught here as well.
DEFAULTS = {
    "platform": "illumina",
    "protocol": "amplicon",
    "variant_caller": "ivar",
    "consensus_caller": "bcftools",
    "assemblers": "spades",
    "pango_database": "test/fixtures/refs/pangolin_db",
    "kraken2_db": "reference/kraken2_db.tar.gz",
    "freyja_barcodes": "test/fixtures/refs/freyja_barcodes.csv",
    "freyja_lineages": "test/fixtures/refs/freyja_lineages.json",
    "additional_annotation": "",
    "sequencing_summary": "",
    "fasta_ends_gz": False,
    "gff_ends_gz": False,
    "primer_bed_ends_gz": False,
    "skip_kraken2": False,
    "skip_variants": False,
    "skip_assembly": False,
    "skip_cutadapt": False,
    "skip_consensus": False,
    "skip_nextclade": False,
    "skip_blast": False,
    "skip_snpeff": False,
    "skip_fastqc": False,
    "skip_fastp": False,
    "skip_ivar_trim": False,
    "save_mpileup": False,
    "skip_markduplicates": True,
    "skip_picard_metrics": False,
    "skip_mosdepth": False,
    "skip_freyja": False,
    "skip_freyja_boot": False,
    "skip_pangolin": False,
    "skip_variants_quast": False,
    "skip_consensus_plots": False,
    "skip_variants_long_table": False,
    "skip_bandage": False,
    "skip_assembly_quast": False,
    "skip_abacas": False,
    "skip_plasmidid": True,
    "skip_pycoqc": False,
    "skip_nanoplot": False,
    "kraken2_variants_host_filter": False,
    "kraken2_assembly_host_filter": True,
    "min_mapped_reads": 1000,
    "min_guppyplex_reads": 10,
    "min_barcode_reads": 100,
}


def expected_plan(c):
    """Independent intended gate for every rule (runtime clauses deferred)."""
    il = c["platform"] != "nanopore"
    no = c["platform"] == "nanopore"
    amp = c["protocol"] == "amplicon"
    met = c["protocol"] == "metagenomic"
    assemblers = set(c["assemblers"].split(","))

    sv = not c["skip_variants"]
    sa = not c["skip_assembly"]
    sc = not c["skip_consensus"]
    out = {
        "prepare_genome": True,
        "stage_fasta": not c["fasta_ends_gz"],
        "stage_gff": not c["gff_ends_gz"],
        "stage_primer_bed": not c["primer_bed_ends_gz"],
        "gunzip_fasta": c["fasta_ends_gz"],
        "gunzip_gff": c["gff_ends_gz"],
        "gunzip_primer_bed": c["primer_bed_ends_gz"],
        "untar_kraken2_db": not c["skip_kraken2"] and c["kraken2_db"] != "",
        "kraken2_build": not c["skip_kraken2"] and c["kraken2_db"] == "",
        "collapse_primers": ((no and not c["skip_mosdepth"])
                             or (amp and sv and not c["skip_mosdepth"])),
        "get_primer_fasta": (amp and sa and not c["skip_cutadapt"] and il),
        "build_bowtie2_index": sv and il,
        "get_nextclade_dataset": sc and not c["skip_nextclade"],
        "make_blast_db": sa and not c["skip_blast"] and il,
        "build_snpeff_db": sv and not c["skip_snpeff"],
        "cat_fastq": il,
        "fastqc_raw": not c["skip_fastqc"] and il,
        "fastp": not c["skip_fastp"] and il,
        "fastp_passthrough": c["skip_fastp"] and il,
        "fastqc_trim": not c["skip_fastp"] and not c["skip_fastqc"] and il,
        "kraken2": not c["skip_kraken2"] and il,
        "align_bowtie2": (sv and il
                          and (c["skip_kraken2"]
                               or not c["kraken2_variants_host_filter"])),
        "align_bowtie2_hostfiltered": (
            sv and il and not c["skip_kraken2"]
            and c["kraken2_variants_host_filter"]),
        "bam_sort_index": sv and il,
        "ivar_trim": (sv and il and not c["skip_ivar_trim"] and amp),
        "bam_sort_index_trimmed": (
            sv and il and not c["skip_ivar_trim"] and amp),
        "route_pre_markdup_trimmed": (
            sv and il and not c["skip_ivar_trim"] and amp),
        "route_pre_markdup_untrimmed": (
            sv and il and (c["skip_ivar_trim"] or not amp)),
        "route_analysis_markdup": (
            sv and il and not c["skip_markduplicates"]),
        "route_analysis_plain": (
            sv and il and c["skip_markduplicates"]),
        "markduplicates": (
            sv and not c["skip_markduplicates"] and amp),
        "markduplicates_wgs": (
            sv and not c["skip_markduplicates"] and met),
        "picard_metrics": (
            sv and il and not c["skip_picard_metrics"] and amp),
        "picard_metrics_wgs": (
            sv and not c["skip_picard_metrics"] and met),
        "mosdepth_genome": (
            sv and il and not c["skip_mosdepth"] and amp),
        "mosdepth_genome_wgs": sv and not c["skip_mosdepth"] and met,
        "plot_mosdepth_genome": sv and not c["skip_mosdepth"],
        "mosdepth_amplicon": (
            sv and il and not c["skip_mosdepth"] and amp),
        "plot_mosdepth_amplicon": sv and not c["skip_mosdepth"] and amp,
        "freyja_variants": (
            sv and not c["skip_freyja"] and amp and il),
        "freyja_variants_wgs": (
            sv and not c["skip_freyja"] and met and il),
        "freyja_demix": (
            sv and not c["skip_freyja"] and c["freyja_barcodes"] != ""
            and c["freyja_lineages"] != ""),
        "freyja_boot": (
            sv and not c["skip_freyja"] and not c["skip_freyja_boot"]
            and c["freyja_barcodes"] != "" and c["freyja_lineages"] != ""),
        "freyja_update": (
            sv and not c["skip_freyja"]
            and (c["freyja_barcodes"] == "" or c["freyja_lineages"] == "")),
        "freyja_demix_updated": (
            sv and not c["skip_freyja"]
            and (c["freyja_barcodes"] == "" or c["freyja_lineages"] == "")),
        "freyja_boot_updated": (
            sv and not c["skip_freyja"] and not c["skip_freyja_boot"]
            and (c["freyja_barcodes"] == "" or c["freyja_lineages"] == "")),
        "call_variants_ivar": (
            sv and il and c["variant_caller"] == "ivar" and amp),
        "call_variants_bcftools": (
            sv and il and c["variant_caller"] == "bcftools" and amp),
        "call_variants_bcftools_wgs": sv and il and met,
        "save_mpileup_ivar": (
            sv and il and c["variant_caller"] == "ivar" and amp
            and c.get("save_mpileup", False)),
        "save_mpileup_bcftools": (
            sv and il and c.get("save_mpileup", False)
            and ((c["variant_caller"] == "bcftools" and amp) or met)),
        "ivar_to_vcf": (
            sv and il and c["variant_caller"] == "ivar" and amp),
        "sort_vcf": (
            sv and il and c["variant_caller"] == "ivar" and amp),
        "norm_vcf_bcftools": (
            sv and il and (c["variant_caller"] == "bcftools" or met)),
        "snpeff_ann": sv and not c["skip_snpeff"],
        "snpsift_extract": sv and not c["skip_snpeff"],
        "consensus_filter": (
            sc and c["consensus_caller"] == "bcftools"
            and c["variant_caller"] == "ivar" and amp and il),
        "consensus_filter_bcftools": (
            sc and c["consensus_caller"] == "bcftools"
            and (c["variant_caller"] == "bcftools" or met) and il),
        "consensus_call": (
            sc and c["consensus_caller"] == "bcftools" and amp and il),
        "consensus_call_wgs": (
            sc and c["consensus_caller"] == "bcftools" and met and il),
        "consensus_ivar": (
            sc and c["consensus_caller"] == "ivar" and amp and il),
        "consensus_ivar_wgs": (
            sc and c["consensus_caller"] == "ivar" and met and il),
        "quast_consensus": sc and not c["skip_variants_quast"],
        "pangolin": (
            sc and not c["skip_pangolin"] and c["pango_database"] != ""),
        "pangolin_updatedata": (
            sc and not c["skip_pangolin"] and c["pango_database"] == ""),
        "pangolin_run_updated": (
            sc and not c["skip_pangolin"] and c["pango_database"] == ""),
        "nextclade": sc and not c["skip_nextclade"],
        "plot_base_density": sc and not c["skip_consensus_plots"],
        "nextclade_clade_mqc": sc and not c["skip_nextclade"],
        "variants_long_table": (
            sv and not c["skip_variants_long_table"] and not c["skip_snpeff"]
            and c["variant_caller"] == "ivar" and amp),
        "variants_long_table_bcftools": (
            sv and not c["skip_variants_long_table"] and not c["skip_snpeff"]
            and il and (c["variant_caller"] == "bcftools" or met)),
        "build_snpeff_db_additional": c["additional_annotation"] != "",
        "additional_annotation": c["additional_annotation"] != "",
        "assembly_fastq": (
            il and (c["skip_kraken2"]
                    or not c["kraken2_assembly_host_filter"])),
        "assembly_kraken2_reads": (
            il and not c["skip_kraken2"]
            and c["kraken2_assembly_host_filter"]),
        "prepare_primer_fasta": amp and sa and not c["skip_cutadapt"] and il,
        "cutadapt": amp and sa and not c["skip_cutadapt"] and il,
        "fastqc_primers": (
            il and amp and sa and not c["skip_cutadapt"]
            and not c["skip_fastqc"]),
        "barcode_qc_manifest": no,
        "barcode_read_count": no,
        "guppyplex_qc": no,
        "pycoqc": no and c["sequencing_summary"] != "" and not c["skip_pycoqc"],
        "artic_guppyplex": no,
        "kraken2_nanopore": no and not c["skip_kraken2"],
        "nanopore_variants_reads_raw": (
            no and (c["skip_kraken2"]
                    or not c["kraken2_variants_host_filter"])),
        "nanopore_variants_reads_kraken2": (
            no and not c["skip_kraken2"]
            and c["kraken2_variants_host_filter"]),
        "nanoplot": no and not c["skip_nanoplot"],
        "artic_minion": no,
        "vcfuniq_nanopore": no,
        "bcftools_stats_nanopore": no,
        "filter_bam_samtools_nanopore": no,
        "mosdepth_genome_nanopore": not c["skip_mosdepth"] and no,
        "mosdepth_amplicon_nanopore": not c["skip_mosdepth"] and no,
        "plot_mosdepth_genome_nanopore": no and not c["skip_mosdepth"],
        "plot_mosdepth_amplicon_nanopore": no and not c["skip_mosdepth"],
        "freyja_variants_nanopore": (
            no and sv and not c["skip_freyja"]),
        "multiqc": il,
        "multiqc_nanopore": no,
    }
    # Assembly tools: 3-way assembler selection with shared skip gates.
    for prefix, skip_key in (
        ("assemble", None),
        ("bandage", "skip_bandage"),
        ("blast_assembly", "skip_blast"),
        ("quast_assembly", "skip_assembly_quast"),
        ("abacas", "skip_abacas"),
        ("plasmidid", "skip_plasmidid"),
    ):
        base = il and sa and (skip_key is None or not c[skip_key])
        spades_rule = (f"{prefix}_spades" if prefix == "assemble"
                       else prefix)
        out[spades_rule] = base and "spades" in assemblers
        out[f"{prefix}_unicycler"] = base and "unicycler" in assemblers
        if prefix != "bandage":
            out[f"{prefix}_minia"] = base and "minia" in assemblers
    return out


SCENARIOS = [
    ("default", {}),
    ("nanopore", {"platform": "nanopore"}),
    ("metagenomic", {"protocol": "metagenomic"}),
    ("nanopore_metagenomic",
     {"platform": "nanopore", "protocol": "metagenomic"}),
    ("skip_fastp", {"skip_fastp": True}),
    ("skip_fastp_skip_kraken2",
     {"skip_fastp": True, "skip_kraken2": True}),
    ("skip_kraken2", {"skip_kraken2": True}),
    ("kraken2_variants_host_filter", {"kraken2_variants_host_filter": True}),
    ("kraken2_assembly_host_filter_off",
     {"kraken2_assembly_host_filter": False}),
    ("skip_variants", {"skip_variants": True}),
    ("skip_consensus", {"skip_consensus": True}),
    ("skip_snpeff", {"skip_snpeff": True}),
    ("skip_pangolin", {"skip_pangolin": True}),
    ("skip_nextclade", {"skip_nextclade": True}),
    ("skip_consensus_plots", {"skip_consensus_plots": True}),
    ("skip_mosdepth", {"skip_mosdepth": True}),
    ("skip_assembly", {"skip_assembly": True}),
    ("skip_cutadapt", {"skip_cutadapt": True}),
    ("skip_fastqc", {"skip_fastqc": True}),
    ("skip_freyja", {"skip_freyja": True}),
    ("skip_freyja_boot", {"skip_freyja_boot": True}),
    ("skip_ivar_trim", {"skip_ivar_trim": True}),
    ("skip_markduplicates_on", {"skip_markduplicates": False}),
    ("skip_picard_metrics", {"skip_picard_metrics": True}),
    ("variant_caller_bcftools", {"variant_caller": "bcftools"}),
    ("consensus_caller_ivar", {"consensus_caller": "ivar"}),
    ("bcftools_and_ivar",
     {"variant_caller": "bcftools", "consensus_caller": "ivar"}),
    ("metagenomic_consensus_ivar",
     {"protocol": "metagenomic", "consensus_caller": "ivar"}),
    ("pango_database_updated", {"pango_database": ""}),
    ("additional_annotation", {"additional_annotation": "custom.gff"}),
    ("ends_gz", {"fasta_ends_gz": True, "gff_ends_gz": True,
                 "primer_bed_ends_gz": True}),
    ("kraken2_db_build", {"kraken2_db": ""}),
    ("freyja_update_branch",
     {"freyja_barcodes": "", "freyja_lineages": ""}),
    ("freyja_barcodes_empty", {"freyja_barcodes": ""}),
    ("sequencing_summary", {"sequencing_summary": "summary.txt"}),
    ("assemblers_unicycler", {"assemblers": "unicycler"}),
    ("assemblers_minia", {"assemblers": "minia"}),
    ("assemblers_unicycler_minia", {"assemblers": "unicycler,minia"}),
    ("assemblers_all", {"assemblers": "spades,unicycler,minia"}),
    ("skip_blast", {"skip_blast": True}),
    ("skip_bandage", {"skip_bandage": True}),
    ("skip_abacas", {"skip_abacas": True}),
    ("skip_assembly_quast", {"skip_assembly_quast": True}),
    ("skip_plasmidid_off", {"skip_plasmidid": False}),
    ("skip_nanoplot", {"skip_nanoplot": True}),
    ("skip_pycoqc", {"skip_pycoqc": True}),
    ("skip_variants_long_table", {"skip_variants_long_table": True}),
    ("skip_variants_quast", {"skip_variants_quast": True}),
    ("metagenomic_markduplicates_on",
     {"protocol": "metagenomic", "skip_markduplicates": False}),
    ("nanopore_host_filter",
     {"platform": "nanopore", "kraken2_variants_host_filter": True}),
    ("plasmidid_unicycler_on",
     {"skip_plasmidid": False, "assemblers": "unicycler"}),
    ("plasmidid_minia_on",
     {"skip_plasmidid": False, "assemblers": "minia"}),
    ("nanopore_sequencing_summary",
     {"platform": "nanopore", "sequencing_summary": "summary.txt"}),
    ("save_mpileup_ivar_on", {"save_mpileup": True}),
    ("save_mpileup_bcftools_on",
     {"save_mpileup": True, "variant_caller": "bcftools"}),
    ("save_mpileup_metagenomic_on",
     {"save_mpileup": True, "protocol": "metagenomic"}),
]


def render_arg(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


PLAN_RE = re.compile(r"^\s*\d+\.\s+(\S+)\s+\[(run|skip)", re.M)


def parse_plan(text):
    states = {}
    for name, state in PLAN_RE.findall(text):
        if name.endswith("_cohort_S1"):
            name = name[:-len("_cohort_S1")]
        if name in states:
            raise AssertionError(f"duplicate plan entry for {name}")
        states[name] = state
    return states


def dry_run(wf_path, overrides, cwd=REPO):
    cmd = [OXO, "dry-run", str(wf_path), "--samples", "first:1"]
    for key, val in overrides.items():
        cmd.extend(["--arg", f"{key}={render_arg(val)}"])
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True,
                          timeout=120)
    if proc.returncode != 0:
        raise AssertionError(f"dry-run failed: {' '.join(cmd)}\n"
                             f"{proc.stdout}\n{proc.stderr}")
    text = proc.stdout + "\n" + proc.stderr
    if re.search(r"(^|\s)error:", text, re.I):
        raise AssertionError(f"dry-run reported error:\n{text}")
    return parse_plan(text)


def compare_plan(states, expected):
    mismatches = []
    for rule in sorted(expected):
        want = "run" if expected[rule] else "skip"
        got = states.get(rule)
        if got != want:
            mismatches.append(f"{rule}: expected {want}, got {got}")
    extra = sorted(set(states) - set(expected))
    if extra:
        mismatches.append(f"unexpected plan rules: {extra}")
    return mismatches


RUNTIME_RE = re.compile(
    r"(?:reads_count\('[^']*'\)"
    r"|regex_extract\('[^']*',\s*'[^']*',\s*1\))"
    r"\s*>\s*(?:config\.\w+|\d+)")


def compile_when(expr):
    """Translate a workflow when expression to Python (runtime -> deferred true)."""
    expr = RUNTIME_RE.sub("True", expr)
    expr = re.sub(r"config\.(\w+)", r'c["\1"]', expr)
    expr = re.sub(r"!(?!=)", " not ", expr)
    expr = expr.replace("&&", " and ").replace("||", " or ").strip()
    if re.search(r"\b(true|false)\b", expr):
        raise AssertionError(f"unexpected boolean literal in when: {expr}")
    code = compile(expr, "<when>", "eval")
    return code


def eval_when(expr, c):
    return bool(eval(compile_when(expr), {"__builtins__": {}}, {"c": c}))


def static_plan(c, whens=None):
    if whens is None:
        whens = {name: rule.get("when") for name, rule in RULES.items()}
    return {name: (True if when is None else eval_when(when, c))
            for name, when in whens.items()}


def as_states(plan):
    return {name: ("run" if val else "skip") for name, val in plan.items()}


class TruthTableBase(unittest.TestCase):
    def test_model_covers_every_rule_and_config_key(self):
        expected = expected_plan(dict(DEFAULTS))
        self.assertEqual(sorted(expected), sorted(RULES))
        self.assertEqual(len(WORKFLOW["rules"]), 115)
        referenced = set()
        for rule in WORKFLOW["rules"]:
            for key in re.findall(r"config\.(\w+)",
                                  rule.get("when", "")):
                referenced.add(key)
        self.assertEqual(sorted(referenced - set(DEFAULTS)), [])
        for key, val in DEFAULTS.items():
            self.assertEqual(WORKFLOW["config"].get(key), val, key)

    def test_static_plan_matches_independent_gate_model(self):
        for name, overrides in SCENARIOS:
            with self.subTest(scenario=name):
                cfg = dict(DEFAULTS)
                cfg.update(overrides)
                expected = expected_plan(cfg)
                states = as_states(static_plan(cfg))
                mismatches = compare_plan(states, expected)
                self.assertEqual(mismatches, [], f"{name}: {mismatches}")

    def test_engine_plan_matches_static_and_model_on_combined_scenario(self):
        # Spot-check the real engine plan against the independent model and
        # the workflow when evaluator on a combined multi-gate config.
        overrides = {
            "platform": "nanopore",
            "skip_variants": True,
            "skip_freyja": True,
            "skip_kraken2": True,
            "skip_fastp": True,
            "skip_consensus": True,
            "skip_pangolin": True,
            "skip_nextclade": True,
            "skip_snpeff": True,
            "skip_consensus_plots": True,
            "skip_assembly": True,
            "skip_mosdepth": True,
        }
        cfg = dict(DEFAULTS)
        cfg.update(overrides)
        expected = expected_plan(cfg)
        states = dry_run(MAIN, overrides)
        mismatches = compare_plan(states, expected)
        self.assertEqual(mismatches, [], mismatches)
        self.assertEqual(states, as_states(static_plan(cfg)))

    def test_every_gate_removal_and_force_on_mutation_flips_a_plan(self):
        cfgs = []
        plans = []
        for _name, overrides in SCENARIOS:
            cfg = dict(DEFAULTS)
            cfg.update(overrides)
            cfgs.append(cfg)
            plans.append(static_plan(cfg))
        for rule in sorted(RULES):
            with self.subTest(rule=rule):
                if "when" not in RULES[rule]:
                    # prepare_genome is the single always-on rule.
                    self.assertEqual(rule, "prepare_genome")
                    continue
                # Some scenario must observe the gate enabled and disabled,
                # otherwise the truth table cannot detect gate mutations.
                self.assertTrue(any(p[rule] for p in plans),
                                f"{rule}: gate never enabled in matrix")
                self.assertTrue(any(not p[rule] for p in plans),
                                f"{rule}: gate never disabled in matrix")
                true_detected = false_detected = False
                for cfg, plan in zip(cfgs, plans):
                    expected = expected_plan(cfg)
                    if not plan[rule]:
                        mut = dict(plan)
                        mut[rule] = eval_when("True", cfg)
                        self.assertTrue(compare_plan(
                            as_states(mut), expected),
                            f"{rule}: gate-on mutation not detected")
                        true_detected = True
                    else:
                        mut = dict(plan)
                        mut[rule] = eval_when("False", cfg)
                        self.assertTrue(compare_plan(
                            as_states(mut), expected),
                            f"{rule}: gate-off mutation not detected")
                        false_detected = True
                    if true_detected and false_detected:
                        break
                self.assertTrue(true_detected and false_detected, rule)

    def test_engine_gate_removal_mutation_is_detected(self):
        text = MAIN.read_text()
        rule = "snpeff_ann"
        overrides = {"skip_snpeff": True}
        pattern = re.compile(
            r'(\[\[rules\]\]\nname = "' + re.escape(rule)
            + r'"\n(?:.*?\n)*?when = ")(.*?)(")')
        match = pattern.search(text)
        self.assertIsNotNone(match, rule)
        mutated = (text[:match.start(2)] + "true" + text[match.end(2):])
        self.assertNotEqual(mutated, text)
        with tempfile.NamedTemporaryFile(
                "w", suffix=".oxoflow", dir=REPO, delete=False) as fh:
            fh.write(mutated)
            tmp_wf = Path(fh.name)
        try:
            cfg = dict(DEFAULTS)
            cfg.update(overrides)
            expected = expected_plan(cfg)
            states = dry_run(tmp_wf, overrides)
            mismatches = compare_plan(states, expected)
            self.assertNotEqual(mismatches, [])
            self.assertTrue(any("snpeff_ann" in m for m in mismatches),
                            mismatches)
        finally:
            tmp_wf.unlink()


if __name__ == "__main__":
    unittest.main()
