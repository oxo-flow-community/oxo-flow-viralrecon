"""Static source/documentation assertions for the workflow and scripts."""

import json
import re
import tomllib
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
WORKFLOW_TEXT = (REPO / "main.oxoflow").read_text()
with open(REPO / "main.oxoflow", "rb") as fh:
    WORKFLOW = tomllib.load(fh)
RULES = {r["name"]: r for r in WORKFLOW["rules"]}
README = (REPO / "README.md").read_text()
METADATA = json.loads((REPO / "metadata.json").read_text())
IVAR_SCRIPT = (REPO / "scripts/ivar_variants_to_vcf.py").read_text()
LONG_TABLE_SCRIPT = (REPO / "scripts/make_variants_long_table.py").read_text()

REGEX_EXTRACT_RE = re.compile(
    r'regex_extract\(\s*(?:\'[^\']*\'|"[^"]*")\s*,\s*'
    r'(?:\'((?:\\.|[^\'])*)\'|"((?:\\.|[^"])*)")'
)


def _paren_errors(text):
    """Raw parenthesis balance errors (the engine's balanced_parens is quote-unaware)."""
    errors = []
    depth = 0
    for i, ch in enumerate(text):
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
            if depth < 0:
                errors.append(f"unexpected ')' at {i}")
                depth = 0
    if depth != 0:
        errors.append(f"unclosed '(' depth={depth}")
    return errors


def _when_paren_errors(when):
    """Validate raw paren balance for the whole when and every regex_extract pattern.

    Both single- and double-quoted regex arguments are parsed. Balanced escaped
    pairs such as ``\\(...\\)`` are allowed because their raw counts cancel;
    lone ``\\(`` / ``\\)`` (either quote style) are rejected.
    """
    errors = [f"when: {e}" for e in _paren_errors(when)]
    matches = list(REGEX_EXTRACT_RE.finditer(when))
    if len(matches) != when.count("regex_extract("):
        errors.append("unparsed regex_extract call (quote style/args)")
    for match in matches:
        pattern = match.group(1) if match.group(1) is not None else match.group(2)
        for err in _paren_errors(pattern):
            errors.append(f"regex pattern {pattern!r}: {err}")
    return errors


class WorkflowStructureTests(unittest.TestCase):
    def test_metadata_scope_matches_rules(self):
        names = [r["name"] for r in WORKFLOW["rules"]]
        self.assertEqual(METADATA["rule_count"], len(names))
        self.assertEqual(sorted(METADATA["scope"]), sorted(names))

    def test_all_config_keys_are_referenced_or_documented_noop(self):
        body = WORKFLOW_TEXT.split("[[sample_groups]]", 1)[1]
        allow = {"save_unaligned"}  # documented deviation 10 (publish-only upstream flag)
        unused = [
            k for k in WORKFLOW["config"]
            if k not in allow and not re.search(r"config\." + re.escape(k) + r"\b", body)
        ]
        self.assertEqual(unused, [])
        self.assertIn("save_unaligned", README)
        self.assertIn("not ported as gates", README)

    def test_new_rules_and_branch_gates(self):
        for name in (
            "fastp_passthrough", "align_bowtie2_hostfiltered",
            "assembly_kraken2_reads", "nanopore_variants_reads_raw",
            "nanopore_variants_reads_kraken2",
        ):
            self.assertIn(name, RULES)
        self.assertIn("config.skip_fastp", RULES["fastp_passthrough"]["when"])
        for rule in ("kraken2", "align_bowtie2", "align_bowtie2_hostfiltered",
                     "assembly_fastq", "assembly_kraken2_reads"):
            self.assertIn("config.skip_fastp || reads_count", RULES[rule]["when"], rule)
        self.assertIn("config.skip_kraken2 || !config.kraken2_variants_host_filter",
                      RULES["align_bowtie2"]["when"])
        self.assertIn("!config.skip_kraken2 && config.kraken2_variants_host_filter",
                      RULES["align_bowtie2_hostfiltered"]["when"])
        self.assertIn("kraken2/{sample}.unclassified_1.fastq.gz",
                      RULES["align_bowtie2_hostfiltered"]["input"][0])
        self.assertIn("assembly/reads/{sample}_1.fastq.gz",
                      RULES["assembly_fastq"]["output"][0])
        self.assertIn("assembly/reads/{sample}_1.fastq.gz",
                      RULES["assembly_kraken2_reads"]["output"][0])
        self.assertIn("config.skip_kraken2 || !config.kraken2_variants_host_filter",
                      RULES["nanopore_variants_reads_raw"]["when"])
        self.assertIn("!config.skip_kraken2 && config.kraken2_variants_host_filter",
                      RULES["nanopore_variants_reads_kraken2"]["when"])
        self.assertIn("reads_count('fastq/{sample}.fastq.gz') > config.min_guppyplex_reads",
                      RULES["artic_minion"]["when"])
        self.assertEqual(RULES["artic_minion"]["input"][2], "reference/primers.bed")
        self.assertNotIn("primers.collapsed.bed", RULES["artic_minion"]["input"])
        self.assertEqual(RULES["kraken2_nanopore"]["input"][1], "reference/kraken2_db")
        self.assertIn('--directory "{input[0]}"', RULES["artic_guppyplex"]["shell"])
        self.assertNotIn("dirname {input[0]}", RULES["artic_guppyplex"]["shell"])
        for rule in ("pangolin", "pangolin_run_updated", "nextclade", "plot_base_density"):
            # upstream: these consume ARTIC_MINION fasta (filtered by guppyplex
            # reads only) and are not gated by the mapped-read filter on nanopore
            self.assertIn("reads_count('fastq/{sample}.fastq.gz') > config.min_guppyplex_reads",
                          RULES[rule]["when"], rule)
            self.assertNotIn("mapped.sorted.bam.flagstat", RULES[rule]["when"], rule)
            self.assertNotIn("filter_bam_samtools_nanopore", RULES[rule].get("depends_on", []), rule)
            # but their illumina branch reads sorted flagstat from bam_sort_index
            self.assertIn("bam_sort_index", RULES[rule]["depends_on"], rule)
        for rule in ("mosdepth_genome_nanopore", "mosdepth_amplicon_nanopore"):
            self.assertIn("!config.skip_mosdepth", RULES[rule]["when"], rule)

    def test_review_fixes_dependencies_and_literal_globs(self):
        min_g = "reads_count('fastq/{sample}.fastq.gz') > config.min_guppyplex_reads"
        for rule in ("artic_minion", "vcfuniq_nanopore",
                     "filter_bam_samtools_nanopore", "bcftools_stats_nanopore"):
            self.assertIn(min_g, RULES[rule]["when"], rule)
        for rule in ("mosdepth_genome_nanopore", "mosdepth_amplicon_nanopore",
                     "freyja_variants_nanopore"):
            when = RULES[rule]["when"]
            self.assertIn(min_g, when, rule)
            self.assertIn("mapped.sorted.bam.flagstat", when, rule)
            self.assertIn("filter_bam_samtools_nanopore", RULES[rule]["depends_on"], rule)
        for rule in ("freyja_demix", "freyja_boot",
                     "freyja_demix_updated", "freyja_boot_updated"):
            when = RULES[rule]["when"]
            self.assertIn(min_g, when, rule)
            self.assertIn("mapped.sorted.bam.flagstat", when, rule)
            self.assertIn("filter_bam_samtools_nanopore", RULES[rule]["depends_on"], rule)
        for rule in ("norm_vcf_bcftools", "snpeff_ann", "snpsift_extract"):
            when = RULES[rule]["when"]
            self.assertIn("sorted.bam.flagstat", when, rule)
            self.assertIn("min_mapped_reads", when, rule)
            if rule in ("norm_vcf_bcftools", "snpeff_ann"):
                self.assertIn("bam_sort_index", RULES[rule]["depends_on"], rule)
        for rule in ("snpeff_ann", "snpsift_extract"):
            when = RULES[rule]["when"]
            self.assertIn(min_g, when, rule)
            self.assertIn(r"SN\s*0\s*number\sof\srecords", when, rule)
        for rule in ("variants_long_table", "variants_long_table_bcftools",
                     "additional_annotation"):
            self.assertEqual(RULES[rule].get("optional"), "any", rule)
            shell = RULES[rule]["shell"]
            self.assertIn("config.samples_list", shell, rule)
            self.assertIn("sample_allowed()", shell, rule)
            self.assertIn("for_samples()", shell, rule)
            self.assertIn("has_glob()", shell, rule)
            self.assertIn("mkdir -p variants/ivar", shell, rule)
            self.assertIn('rm -f "$q"', shell, rule)
            self.assertIn("[ ! -f \"$vcf\" ]", shell, rule)
            self.assertNotIn('[ -f "$vcf" ] || exit 1', shell, rule)
            # no shared-directory globbing from literal input slots; derive
            # exact canonical paths from the selected sample list
            self.assertIn('variants/ivar/${s}.sorted.vcf.gz', shell, rule)
            self.assertIn('variants/ivar/consensus/bcftools/pangolin/${s}.pangolin.csv',
                          shell, rule)
            self.assertIn("config.skip_pangolin", shell, rule)
            for forbidden in ("for vcf in {input[0]}", "for txt in {input[1]}",
                              "for csv in {input[2]}", "for csv in {input[4]}"):
                self.assertNotIn(forbidden, shell, rule)
        for rule in ("align_bowtie2", "align_bowtie2_hostfiltered"):
            shell = RULES[rule]["shell"]
            self.assertIn("samtools view -H", shell, rule)
            self.assertIn('mapped=$(samtools view -c -F4 "$bam")', shell, rule)
            self.assertIn("0 mapped alignments is a legitimate", shell, rule)
            self.assertNotIn("mapped -le 0", shell, rule)
            self.assertNotIn("mapped <= 0", shell, rule)
            self.assertNotIn("$mapped\" -le 0", shell, rule)

    def test_platform_gates_on_illumina_only_branches(self):
        for name, rule in RULES.items():
            when = rule.get("when", "")
            if name == "make_blast_db":
                continue  # already contains the platform gate
            if name in {
                "assemble_unicycler", "bandage_unicycler", "blast_assembly_unicycler",
                "quast_assembly_unicycler", "abacas_unicycler", "assemble_minia",
                "blast_assembly_minia", "quast_assembly_minia", "abacas_minia",
                "plasmidid", "plasmidid_unicycler", "plasmidid_minia",
                "call_variants_bcftools", "call_variants_bcftools_wgs",
                "variants_long_table_bcftools",
            }:
                self.assertIn("config.platform != 'nanopore'", when, name)

    def test_strict_shells_and_fail_closed_patterns(self):
        # Every rule shell (not a hand-picked subset) must be strict and must
        # not hide command failures.
        for name, rule in RULES.items():
            shell = rule["shell"]
            self.assertIn("set -euo pipefail", shell, name)
            self.assertNotIn("|| true", shell, name)
        # long-table placeholders are only produced inside the verified zero branch
        for name in ("variants_long_table", "variants_long_table_bcftools",
                     "additional_annotation"):
            shell = RULES[name]["shell"]
            self.assertIn("mktemp -d", shell, name)
            self.assertIn("data_rows", shell, name)
            self.assertIn('printf \'SAMPLE', shell, name)
            self.assertNotIn('[ -f variants_long_table.csv ] ||', shell, name)
            self.assertNotIn("mkdir -p bcftools_query snpsift pangolin", shell, name)
            self.assertIn("--output_file", shell, name)
            self.assertIn("abspath()", shell, name)

    def test_snpeff_additional_and_ivar_fixes_present(self):
        build = RULES["build_snpeff_db_additional"]["shell"]
        self.assertNotIn("$PWD/../reference", build)
        self.assertNotIn(".tmp/reference", build)
        self.assertIn("gtf22", build)
        self.assertIn("gff3", build)
        self.assertIn("mktemp -d", build)
        self.assertIn("snpEffectPredictor.bin", build)
        self.assertIn('"-${fmt}"', build)
        self.assertIn("unsupported additional_annotation format", build)
        add = RULES["additional_annotation"]["shell"]
        self.assertIn("mktemp -d", add)
        self.assertIn("abspath()", add)
        self.assertNotIn("NC_045512.2", WORKFLOW_TEXT)
        ivar_code = "\n".join(
            line for line in IVAR_SCRIPT.splitlines()
            if not line.lstrip().startswith("#")
        )
        self.assertNotIn("is True", ivar_code)
        self.assertNotIn("af > 0.4 or af < 0.6", ivar_code)
        self.assertIn("0.4 < af < 0.6", ivar_code)
        self.assertIn("_is_pass_true", IVAR_SCRIPT)
        self.assertIn("except (TypeError, ValueError)", IVAR_SCRIPT)
        self.assertNotIn("from matplotlib import table", LONG_TABLE_SCRIPT)
        self.assertIn('table[["REF_DP", "ALT_DP", "DP"]]', LONG_TABLE_SCRIPT)
        env = (REPO / "envs/variants_long_table.yaml").read_text()
        self.assertIn("bioconda::snpeff=5.0", env)
        self.assertIn("bioconda::snpsift=4.3.1t", env)

    def test_align_ivar_kraken_and_primer_branch_shells(self):
        for name in ("align_bowtie2", "align_bowtie2_hostfiltered"):
            shell = RULES[name]["shell"]
            self.assertIn("pipefail", shell)
            self.assertIn("samtools quickcheck", shell)
            self.assertIn("samtools view -c -F4", shell)
            self.assertNotIn("2>|", shell)
            self.assertIn("mktemp -d", shell)
        mpileup = RULES["call_variants_ivar"]["shell"]
        # upstream emits optional *.mpileup; the port separates that stream
        # into save_mpileup_ivar and never writes an empty placeholder
        self.assertIn("| ivar", mpileup)
        self.assertNotIn("tee", mpileup)
        self.assertIn("save_mpileup_ivar", RULES)
        self.assertIn("save_mpileup_bcftools", RULES)
        kn = RULES["kraken2_nanopore"]["shell"]
        self.assertIn("--output /dev/null", kn)
        self.assertIn("pigz -p", kn)
        self.assertIn("pigz -t", kn)
        self.assertNotIn("mv kraken2/", kn)
        self.assertIn('--unclassified-out "$tmp/', kn)
        self.assertIn('--report "$tmp/', kn)
        cut = RULES["cutadapt"]["shell"]
        self.assertIn("config.threeprime_adapters", cut)
        self.assertIn("-a", cut)
        self.assertIn("-g", cut)
        prep = RULES["prepare_primer_fasta"]["shell"]
        self.assertIn("config.skip_noninternal_primers", prep)
        self.assertIn('cp "{input[0]}" "{output[0]}"', prep)
        art = RULES["artic_minion"]["shell"]
        self.assertIn("mktemp -d", art)
        self.assertIn("--read-file", art)
        self.assertIn("--bed", art)

    def test_readme_documents_fixes(self):
        for needle in (
            "fastp_passthrough", "align_bowtie2_hostfiltered",
            "assembly_kraken2_reads", "nanopore_variants_reads_kraken2",
            "nanopore_variants_reads_raw", "threeprime_adapters",
            "skip_noninternal_primers", "min_guppyplex_reads",
            "0.4 < af < 0.6", "gtf22", "pigz", "save_unaligned",
            "not ported as gates", "carries local fixes for inherited",
            "config.samples_list", "stale per-sample files",
            r"\x28", "Freyja demix/boot",
        ):
            self.assertIn(needle, README, needle)

    def test_when_regex_parens_balanced_for_engine_parser(self):
        # The engine's grouped-when balanced_parens scan is quote-unaware:
        # raw parenthesis counts across the whole expression and every
        # regex_extract pattern (single- or double-quoted) must balance.
        for name, rule in RULES.items():
            when = rule.get("when", "")
            self.assertEqual(_when_paren_errors(when), [], name)

    def test_when_paren_guard_catches_escaped_and_double_quoted_variants(self):
        bad = [
            r"config.x && regex_extract('f', '^(\d+) \+ \d+ mapped \(', 1) > 1",
            r"config.x && regex_extract('f', 'mapped \)', 1) > 1",
            r'config.x && regex_extract("f", "mapped \(", 1) > 1',
            r"((config.platform == 'nanopore' && regex_extract('f', '(\d+) \(', 1) > 1) || (config.platform != 'nanopore' && regex_extract('g', '(\d+) \(', 1) > 1))",
        ]
        for when in bad:
            self.assertNotEqual(_when_paren_errors(when), [], when)
        # A balanced escaped pair is harmless to the engine's raw scan.
        safe = r"config.x && regex_extract('f', 'mapped \(literal\)', 1) > 1"
        self.assertEqual(_when_paren_errors(safe), [])

    def test_multiqc_awk_regex_portable_and_shells_avoid_hex_paren(self):
        # Engine when-parser workaround (\x28) must never leak into shell
        # bodies: BusyBox awk rejects it and GNU gawk treats it as a metachar.
        for name, rule in RULES.items():
            self.assertNotIn("\\x28", rule.get("shell", ""), name)
        for name in ("multiqc", "multiqc_nanopore"):
            mq = RULES[name]["shell"]
            self.assertIn("mapped [(]", mq, name)
            self.assertNotIn("mapped \\x28", mq, name)
            self.assertIn("set -euo pipefail", mq, name)
            self.assertIn('[ -f "$flagstat" ] || continue', mq, name)
            self.assertNotIn('[ -n "{config.multiqc_title}" ] &&', mq, name)

    def test_freyja_data_row_guard_and_boot_filenames(self):
        for name in ("freyja_demix", "freyja_boot", "freyja_demix_updated",
                     "freyja_boot_updated"):
            shell = RULES[name]["shell"]
            self.assertIn("n_rows=", shell, name)
            self.assertIn("$2 ~ /^[0-9]+$/", shell, name)
            self.assertIn("$11 ~ /^[0-9]*[.]?[0-9]+([eE][+-]?[0-9]+)?$/", shell, name)
            self.assertIn("no usable variant rows", shell, name)
            # PASS is not the Freyja predicate (iVar emits PASS=FALSE rows and
            # Freyja uses ALT_FREQ of every variant row).
            self.assertNotIn('$14 == "TRUE"', shell, name)
            self.assertNotIn('$13 == "TRUE"', shell, name)
            self.assertNotIn("n_pass", shell, name)
            if "updated" not in name:
                self.assertIn("n_match=", shell, name)
                self.assertIn("no variant matches a barcode mutation", shell, name)
        for name in ("freyja_boot", "freyja_boot_updated"):
            shell = RULES[name]["shell"]
            outputs = RULES[name]["output"]
            self.assertIn(
                "variants/freyja/bootstrap/{sample}_lineages.csv", outputs)
            self.assertIn(
                "variants/freyja/bootstrap/{sample}_summarized.csv", outputs)
            self.assertIn(
                "variants/freyja/bootstrap/{sample}_lineages.pdf", outputs)
            self.assertIn(
                "variants/freyja/bootstrap/{sample}_summarized.pdf", outputs)
            self.assertIn("{sample}_lineages.csv", shell, name)
            self.assertIn("{sample}_lineages.pdf", shell, name)
            self.assertIn('mv -- "$tmp/{sample}_lineages.pdf"', shell, name)

    def test_nanopore_mosdepth_plot_and_multiqc_wiring(self):
        amp = RULES["mosdepth_amplicon_nanopore"]
        self.assertIn("--fast-mode --use-median --thresholds 0,1,10,50,100,500",
                      amp["shell"])
        self.assertTrue(any(o.endswith("{sample}.amplicon.mosdepth.summary.txt") for o in amp["output"]))
        self.assertTrue(any(o.endswith("{sample}.amplicon.regions.bed.gz") for o in amp["output"]))
        self.assertFalse(any("all_samples_amplicon_coverage_mqc.tsv" in o for o in amp["output"]))
        genome = RULES["mosdepth_genome_nanopore"]
        self.assertIn("--fast-mode --by 200", genome["shell"])
        for name in ("plot_mosdepth_genome_nanopore", "plot_mosdepth_amplicon_nanopore"):
            self.assertIn(name, RULES)
            self.assertIn("plot_mosdepth_regions.r", RULES[name]["shell"])
            self.assertNotIn("|| :", RULES[name]["shell"])
            # upstream gates nanopore mosdepth plots on !skip_mosdepth only
            self.assertEqual(RULES[name]["when"],
                             "config.platform == 'nanopore' && !config.skip_mosdepth")
            self.assertIn('[ "$eff_ncol" -eq 5 ]', RULES[name]["shell"])
            self.assertIn("cannot determine regions columns", RULES[name]["shell"])
            self.assertIn("NO_INPUTS.txt", RULES[name]["shell"])
            # selected-sample + nanopore gate filtering (stale beds dropped)
            self.assertIn("samples_csv", RULES[name]["shell"])
            self.assertNotIn("{sample}", RULES[name]["shell"])
            self.assertIn(".mapped.sorted.bam.flagstat", RULES[name]["shell"])
            self.assertIn("fastq/${samp}.fastq.gz", RULES[name]["shell"])
            self.assertIn("config.min_mapped_reads", RULES[name]["shell"])
            self.assertIn("config.min_guppyplex_reads", RULES[name]["shell"])
        for name in ("plot_mosdepth_genome", "plot_mosdepth_amplicon"):
            shell = RULES[name]["shell"]
            # production illumina mosdepth beds are upstream {sample}.regions.bed.gz
            self.assertTrue(RULES[name]["input"][0].endswith("*.regions.bed.gz"))
            self.assertIn('samp=$(basename "$bed" .regions.bed.gz)', shell)
            self.assertIn("--input_suffix .regions.bed.gz", shell)
            self.assertIn("--output_suffix mosdepth", shell)
            self.assertNotIn(".mosdepth.regions.bed.gz", shell)
            self.assertIn(".sorted.bam.flagstat", shell)
            self.assertIn("samples_csv", shell)
            self.assertNotIn("{sample}", shell)
            # heatmap only when upstream R would emit it (5-column named
            # multi-sample regions), never for 4-column genome regions
            self.assertIn('[ "$eff_ncol" -eq 5 ]', shell)
            self.assertNotIn('if [ "${#beds[@]}" -gt 1 ]; then', shell)
            # empty upstream channel (all samples filtered) leaves an empty
            # output directory, no placeholder TSV/PDF sentinel
            self.assertNotIn("NO_INPUTS.txt", shell)
            self.assertIn("upstream plot channel empty", shell)
            self.assertIn("mkdir -p -- \"$outdir\"", shell)
        self.assertIn("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
                      RULES["plot_mosdepth_amplicon_nanopore"]["output"])
        np_multi = RULES["multiqc_nanopore"]["expand_inputs"]
        patterns = [item["pattern"] for item in np_multi]
        self.assertIn("kraken2/{sample}.report.txt", patterns)
        self.assertIn("variants/bcftools_stats/{sample}.bcftools.stats.txt", patterns)
        self.assertIn("variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv",
                      patterns)
        self.assertNotIn("kraken2/{sample}.kraken2.report.txt", patterns)
        self.assertNotIn("variants/ivar/{sample}.bcftools_stats.txt", patterns)
        # Illumina MultiQC keeps its own producer paths
        ill_patterns = [item["pattern"] for item in RULES["multiqc"]["expand_inputs"]]
        self.assertIn("kraken2/{sample}.kraken2.report.txt", ill_patterns)
        self.assertIn("variants/ivar/{sample}.bcftools_stats.txt", ill_patterns)

    def test_strict_staging_rules_clear_and_validate(self):
        staged = (
            "bam_sort_index", "bam_sort_index_trimmed", "markduplicates",
            "markduplicates_wgs", "picard_metrics", "picard_metrics_wgs",
            "quast_consensus", "blast_assembly", "blast_assembly_unicycler",
            "blast_assembly_minia",
        )
        for name in staged:
            shell = RULES[name]["shell"]
            self.assertIn("mktemp -d", shell, name)
            self.assertIn("trap", shell, name)
            self.assertIn("exit 1", shell, name)
            if name == "quast_consensus":
                self.assertIn('rm -rf -- "$outdir"', shell)
            else:
                self.assertRegex(shell, r"rm -f .*\{output\[0\]\}", name)
        for name in ("plasmidid", "plasmidid_unicycler", "plasmidid_minia"):
            shell = RULES[name]["shell"]
            self.assertIn('rm -rf -- "$out"', shell, name)
            self.assertIn("plasmidID produced no output directory", shell, name)
        nxt = RULES["get_nextclade_dataset"]["shell"]
        self.assertIn('rm -rf -- "$out"', nxt)
        self.assertIn("mktemp -d", nxt)
        self.assertIn("produced no dataset", nxt)
        self.assertIn("--output-dir \"$tmp\"", nxt)

    def test_multiqc_per_run_scratch_cleanup(self):
        for name in ("multiqc", "multiqc_nanopore"):
            mq = RULES[name]["shell"]
            self.assertIn('mktemp -d "${TMPDIR:-/tmp}/multiqc.XXXXXX"', mq, name)
            self.assertIn("trap 'rm -rf \"$tmp\"' EXIT", mq, name)
            self.assertIn('mc_work="$tmp/multiqc_work"', mq, name)
            self.assertIn("rm -rf multiqc_work multiqc_data", mq, name)
            self.assertIn('for json in "$mc_work"/*.fastp.json', mq, name)
            self.assertIn('for flagstat in "$mc_work"/*.sorted.bam.flagstat', mq, name)
            self.assertIn('"$mc_work/fail_mapped_samples_mqc.tsv"', mq, name)
            self.assertNotIn("mkdir -p multiqc_work", mq, name)
            self.assertNotIn("multiqc_work/*.fastp.json", mq, name)
            self.assertNotIn("multiqc_work/*.sorted.bam.flagstat", mq, name)
        self.assertEqual(RULES["multiqc"]["when"], "config.platform != 'nanopore'")
        self.assertEqual(RULES["multiqc_nanopore"]["when"],
                         "config.platform == 'nanopore'")
        self.assertEqual(len(RULES["multiqc"]["output"]), 4)
        self.assertEqual(len(RULES["multiqc_nanopore"]["output"]), 3)
        self.assertNotIn(
            "summary_assembly_metrics_mqc.csv",
            "\n".join(RULES["multiqc_nanopore"]["output"]),
        )
        mqnp = RULES["multiqc_nanopore"]["shell"]
        self.assertNotIn("mv summary_assembly_metrics_mqc.csv", mqnp)
        self.assertIn("--platform nanopore", mqnp)
        self.assertIn("scripts/multiqc_config_nanopore.yml", mqnp)
        np_block = (REPO / "scripts/multiqc_to_custom_csv.py").read_text().split(
            'elif args.PLATFORM == "nanopore":', 1
        )[1].split("else:", 1)[0]
        self.assertIn("_variants_metrics_mqc.csv", np_block)
        self.assertNotIn("_assembly_metrics_mqc.csv", np_block)


class BranchCoverageGuardTests(unittest.TestCase):
    """Static guards so gated rules and fail-closed stale clears stay tested."""

    STALE_CLEAR_LINES = {
        "gunzip_fasta": 'rm -f -- "{output[0]}"',
        "gunzip_gff": 'rm -f -- "{output[0]}"',
        "gunzip_primer_bed": 'rm -f -- "{output[0]}"',
        "untar_kraken2_db": 'rm -rf -- "$out"',
        "kraken2_build": 'rm -rf -- "{output[0]}"',
        "get_primer_fasta": 'rm -f "{output[0]}"',
        "build_bowtie2_index":
            "rm -f {output[0]} {output[1]} {output[2]} {output[3]} "
            "{output[4]} {output[5]}",
        "mosdepth_genome_wgs":
            'rm -f -- "{output[0]}" "{output[1]}" "{output[2]}" "{output[3]}"',
        "pangolin_updatedata": 'rm -rf -- "{output[0]}"',
        "nextclade_clade_mqc": 'rm -f "{output[0]}"',
        "prepare_genome": 'rm -f -- "{output[0]}" "{output[1]}"',
        "build_snpeff_db": 'rm -rf -- "{output[0]}" "{output[1]}"',
        "make_blast_db": 'rm -rf -- "$root/reference/blastdb"',
        "bandage": 'rm -f -- "{output[0]}" "{output[1]}"',
        "bandage_unicycler":
            'rm -f -- "{output[0]}" "{output[1]}"',
        "quast_assembly": 'rm -rf -- "$outdir" "$outtsv"',
        "quast_assembly_unicycler":
            'rm -rf -- "$outdir" "$outtsv"',
        "quast_assembly_minia": 'rm -rf -- "$outdir" "$outtsv"',
        "abacas":
            'rm -f -- "{output[0]}" "{output[1]}" '
            '"{output[2]}" "{output[3]}" "{output[4]}"',
        "abacas_unicycler":
            'rm -f -- "{output[0]}" "{output[1]}" '
            '"{output[2]}" "{output[3]}" "{output[4]}"',
        "abacas_minia":
            'rm -f -- "{output[0]}" "{output[1]}" '
            '"{output[2]}" "{output[3]}" "{output[4]}"',
        "plot_base_density":
            'rm -f -- "{output[0]}" "{output[1]}" "{output[2]}" '
            '"{output[3]}"',
    }

    PHASE2_RULES = (
        "prepare_genome", "build_snpeff_db", "make_blast_db",
        "bandage", "bandage_unicycler", "quast_assembly",
        "quast_assembly_unicycler", "quast_assembly_minia",
        "abacas", "abacas_unicycler", "abacas_minia",
        "plot_base_density",
    )

    PHASE3_RULES = (
        "cat_fastq", "fastqc_raw", "fastp", "fastqc_trim", "kraken2",
        "mosdepth_genome", "mosdepth_amplicon", "freyja_variants",
        "freyja_variants_wgs", "freyja_update", "snpeff_ann",
        "snpsift_extract", "pangolin", "pangolin_run_updated", "nextclade",
        "fastqc_primers", "assemble_spades", "assemble_unicycler",
        "assemble_minia", "barcode_qc_manifest", "pycoqc", "nanoplot",
        "bcftools_stats_nanopore", "freyja_variants_nanopore",
    )

    @classmethod
    def reference_text(cls):
        # Textual reference check only (never proof of executed coverage).
        # Exclude this static-guard file so it cannot satisfy itself.
        files = [
            path for path in (REPO / "test").rglob("*")
            if path.is_file()
            and "__pycache__" not in path.parts
            and path.name != Path(__file__).name
            and path.suffix in (".py", ".sh")
        ]
        return "\n".join(path.read_text(errors="replace") for path in files)

    def test_every_rule_name_has_a_textual_test_reference(self):
        """Textual guard: each rule name appears in some other test file.

        This is intentionally weak: it does not prove the referenced branch is
        executed. Executed coverage is asserted by the rule/engine suites.
        """
        text = self.reference_text()
        missing = [
            name for name in sorted(RULES)
            if not re.search(r"(?<![A-Za-z0-9_])" + re.escape(name)
                             + r"(?![A-Za-z0-9_])", text)
        ]
        self.assertEqual(
            missing, [],
            "rule(s) with no textual test reference (add executed branch "
            "coverage): " + ", ".join(missing),
        )

    def _assert_stale_guards_present_before_tools(self, rules):
        tools = ("gzip -cd", "tar -C", "kraken2-build", "bedtools",
                 "bowtie2-build", "mosdepth", "pangolin", "python3 -",
                 "samtools", "snpEff", "makeblastdb", "Bandage",
                 "quast.py", "abacas.pl", "Rscript")
        for name, line in self.STALE_CLEAR_LINES.items():
            lines = rules[name]["shell"].splitlines()
            clear_idx = next((i for i, text in enumerate(lines)
                              if text.strip() == line), None)
            self.assertIsNotNone(clear_idx, f"{name}: missing {line}")
            tool_idx = next((i for i, text in enumerate(lines)
                             if text.strip().startswith(tools)), None)
            self.assertIsNotNone(tool_idx, f"{name}: no tool command")
            self.assertLess(clear_idx, tool_idx, name)

    def test_stale_output_guards_present_before_tools(self):
        self._assert_stale_guards_present_before_tools(RULES)

    def _assert_phase2_rule_guards(self, rules, names):
        for name in names:
            shell = rules[name]["shell"]
            lines = [line.strip() for line in shell.splitlines()]
            self.assertIn("mktemp -d", shell, name)
            self.assertIn("cleanup_scratch() {", shell, name)
            self.assertIn("trap cleanup_scratch EXIT", shell, name)
            guard_idx = next(
                (i for i, line in enumerate(lines)
                 if f'|| {{ echo "{name}:' in line), None)
            self.assertIsNotNone(guard_idx, f"{name}: no fail-closed guard")
            publish_idx = next(
                (i for i, line in enumerate(lines)
                 if line.startswith("mv -- ")), None)
            self.assertIsNotNone(publish_idx, f"{name}: no guarded publish")
            self.assertLess(guard_idx, publish_idx, name)

    def test_phase2_rules_use_scratch_traps_and_fail_closed_guards(self):
        self._assert_phase2_rule_guards(RULES, self.PHASE2_RULES)

    def test_phase2_guard_removal_mutations_break_checks(self):
        # Removing every fail-closed guard line for one rule must make the
        # static helper fail (the helper requires a guard before publish).
        # Individual guards are exercised at runtime by the branch/output-guard
        # mutation tests in test_rule_branch_coverage_phase2.py.
        for name in self.PHASE2_RULES:
            shell = RULES[name]["shell"]
            guard_lines = [line for line in shell.splitlines(keepends=True)
                           if f'|| {{ echo "{name}:' in line]
            self.assertTrue(guard_lines, name)
            mutated = "".join(
                ":\n" if line in guard_lines else line
                for line in shell.splitlines(keepends=True)
            )
            self.assertNotIn(guard_lines[0], mutated, name)
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self._assert_phase2_rule_guards(mutated_rules, (name,))

    def _assert_phase3_rule_guards(self, rules, names):
        for name in names:
            shell = rules[name]["shell"]
            lines = [line.strip() for line in shell.splitlines()]
            self.assertIn("set -euo pipefail", shell, name)
            self.assertNotIn("|| true", shell, name)
            self.assertNotIn("\\x28", shell, name)
            self.assertIn(
                f'mktemp -d "${{TMPDIR:-/tmp}}/{name}', shell, name)
            self.assertIn('cleanup_scratch() { rm -rf -- "$tmp"; }', shell, name)
            self.assertIn("trap cleanup_scratch EXIT", shell, name)
            clear_lines = [line for line in lines
                           if line.startswith("rm -f -- ")]
            self.assertEqual(len(clear_lines), 1, name)
            clear_line = clear_lines[0]
            for idx in range(len(rules[name]["output"])):
                self.assertIn(f"{{output[{idx}]}}", clear_line, name)
            guard_idx = next(
                (i for i, line in enumerate(lines)
                 if f'|| {{ echo "{name}:' in line), None)
            self.assertIsNotNone(guard_idx, f"{name}: no fail-closed guard")
            publish = [i for i, line in enumerate(lines)
                       if line.startswith("mv -- ") and "{output[" in line]
            self.assertTrue(publish, f"{name}: no output publish")
            self.assertGreater(min(publish), guard_idx, name)
            self.assertTrue(
                all(line.startswith("mv -- ") for line in lines
                    if line.startswith("mv ")), name)
            # Input/output paths may be absolute (config.raw_dir, --arg
            # overrides); never blindly prefix them with $wd.
            self.assertIsNone(self.WD_PREFIX_RE.search(shell), name)
            path_rules = {
                "fastqc_raw", "fastp", "fastqc_trim", "snpeff_ann",
                "nextclade", "fastqc_primers", "assemble_spades",
                "assemble_unicycler", "assemble_minia",
            }
            if name in path_rules:
                self.assertIn("resolve_path() {", shell, name)
                self.assertIn('case "$1" in', shell, name)
                self.assertIn('in0=$(resolve_path "{input[0]}")', shell, name)
            if name == "fastp":
                # fastp legitimately emits 0-byte gzip outputs when no reads
                # pass/write; require presence and validate only non-empty.
                self.assertIn('[ -f "$tmp/$f" ]', shell, name)
                self.assertIn('if [ -s "$tmp/$f" ]; then', shell, name)
            if name == "snpeff_ann":
                # Upstream snpEff summary is an HTML fragment (no <html>).
                self.assertIn("grep -qi 'snpEff'", shell, name)
                self.assertNotIn("grep -qi '<html'", shell, name)
            if name == "cat_fastq":
                self.assertIn("[ $((n % 4)) -eq 0 ]", shell, name)
            if name in ("assemble_spades", "assemble_unicycler",
                        "assemble_minia"):
                self.assertNotIn("$wd/.tmp", shell, name)
                self.assertIn('cd "$tmp" || exit 1', shell, name)
            if name in ("pangolin", "pangolin_run_updated"):
                self.assertIn('export XDG_CACHE_HOME="$tmp/xdg_cache"', shell, name)
                self.assertIn('mkdir -p "$XDG_CACHE_HOME"', shell, name)
                self.assertNotIn("/tmp/.cache", shell, name)
            code = "\n".join(line for line in lines
                             if not line.startswith("#"))
            if name == "pycoqc":
                self.assertNotIn("--json_output", code)
                self.assertIn("--json_outfile", code)
            if name == "nanoplot":
                for bad in ("--N ", "--drop-outs", "--maxlength", "--tsv_stats"):
                    self.assertNotIn(bad, code, name)
                self.assertIn("--fastq", code)
                self.assertIn("--outdir", code)
                self.assertIn("--threads", code)
            if name == "barcode_qc_manifest":
                self.assertIn('if [ "$count" -ge {config.min_barcode_reads} ]; then',
                              shell)
                self.assertIn("FNR > 1 && $2 !~ /^[0-9]+$/", shell)
                self.assertIsNone(
                    re.search(r"(?<!F)NR > 1 && \$2 !~ /^[0-9]+$/", shell))

    def test_phase3_rules_use_scratch_traps_and_fail_closed_guards(self):
        self.assertEqual(len(self.PHASE3_RULES), 24)
        self._assert_phase3_rule_guards(RULES, self.PHASE3_RULES)

    WD_PREFIXED_RULES = (
        "get_nextclade_dataset", "quast_consensus", "bandage",
        "bandage_unicycler", "blast_assembly", "blast_assembly_unicycler",
        "blast_assembly_minia", "quast_assembly", "quast_assembly_unicycler",
        "quast_assembly_minia", "abacas", "abacas_unicycler", "abacas_minia",
        "plasmidid", "plasmidid_unicycler", "plasmidid_minia",
        "plot_mosdepth_genome_nanopore", "plot_mosdepth_amplicon_nanopore",
    )

    GLOB_INPUT_RULES = (
        "quast_consensus", "quast_assembly", "quast_assembly_unicycler",
        "quast_assembly_minia", "plot_mosdepth_genome_nanopore",
        "plot_mosdepth_amplicon_nanopore",
    )

    # Catch the historical $wd placeholder prefix in literal, quoted and
    # braced forms: $wd/{, "$wd"/{, ${wd}/{, "${wd}"/{, and $PWD variants.
    WD_PREFIX_RE = re.compile(
        r"""(\$\{?(?:wd|PWD)\}?)[\"']?/\{""")

    def _assert_no_wd_prefixed_placeholders(self, rules):
        for name, rule in rules.items():
            shell = rule.get("shell", "")
            match = self.WD_PREFIX_RE.search(shell)
            self.assertIsNone(
                match, f"{name}: {match.group(0) if match else ''}")

    def test_no_rule_prefixes_placeholder_paths_with_wd(self):
        self._assert_no_wd_prefixed_placeholders(RULES)
        self.assertIsNone(self.WD_PREFIX_RE.search(WORKFLOW_TEXT))

    def test_glob_input_rules_expand_patterns_space_safely(self):
        for name in self.GLOB_INPUT_RULES:
            shell = RULES[name]["shell"]
            self.assertIn("glob_matches() {", shell, name)
            self.assertIn('compgen -G "$1"', shell, name)
            self.assertIn('glob_matches "{input[0]}"', shell, name)
            self.assertNotRegex(shell, r'\(\s*\{input\[0\]\}\s*\)', name)

    def test_wd_prefix_mutation_is_detected_for_whole_class(self):
        self.assertEqual(len(self.WD_PREFIXED_RULES), 18)
        # Exercise literal, quoted, $PWD and braced mutation forms across the
        # whole class so the regex-based guard cannot regress to a literal
        # substring check.
        variants = (
            '"$wd/{output[0]}"',
            '"$PWD/{output[0]}"',
            '"$wd"/{output[0]}"',
            '"$PWD"/{output[0]}"',
            '${wd}/{output[0]}',
            '"${wd}"/{output[0]}',
            '"${PWD}"/{output[0]}',
        )
        for variant in variants:
            for name in self.WD_PREFIXED_RULES:
                shell = RULES[name]["shell"]
                self.assertIn('"{output[0]}"', shell, name)
                mutated = shell.replace('"{output[0]}"', variant, 1)
                self.assertNotEqual(mutated, shell, name)
                mutated_rules = dict(RULES)
                mutated_rules[name] = dict(RULES[name], shell=mutated)
                with self.assertRaises(
                        AssertionError, msg=f"{name}: {variant}"):
                    self._assert_no_wd_prefixed_placeholders(mutated_rules)
        # Mutation of the shared helper/call style: a single phase-3 shell
        # reverted to the historical $wd prefix must fail the global guard.
        shell = RULES["nextclade"]["shell"]
        mutated = shell.replace('"{input[0]}"', '"$wd/{input[0]}"', 1)
        self.assertNotEqual(mutated, shell)
        mutated_rules = dict(RULES)
        mutated_rules["nextclade"] = dict(RULES["nextclade"], shell=mutated)
        with self.assertRaises(AssertionError):
            self._assert_no_wd_prefixed_placeholders(mutated_rules)

    def test_phase3_guard_removal_mutations_break_checks(self):
        for name in self.PHASE3_RULES:
            shell = RULES[name]["shell"]
            guard_lines = [line for line in shell.splitlines(keepends=True)
                           if f'|| {{ echo "{name}:' in line]
            self.assertTrue(guard_lines, name)
            mutated = "".join(
                ":\n" if line in guard_lines else line
                for line in shell.splitlines(keepends=True)
            )
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self._assert_phase3_rule_guards(mutated_rules, (name,))

    def test_phase3_clear_line_removal_mutations_break_checks(self):
        for name in self.PHASE3_RULES:
            shell = RULES[name]["shell"]
            clear = [line for line in shell.splitlines(keepends=True)
                     if line.startswith("rm -f -- ")]
            self.assertEqual(len(clear), 1, name)
            mutated = shell.replace(clear[0], ":\n", 1)
            self.assertNotEqual(mutated, shell, name)
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self._assert_phase3_rule_guards(mutated_rules, (name,))

    def test_directory_cleanup_uses_declared_outputs_and_guards_input(self):
        for name in ("untar_kraken2_db", "kraken2_build",
                     "pangolin_updatedata"):
            shell = RULES[name]["shell"]
            self.assertNotIn("rm -rf reference/", shell, name)
        self.assertIn('"{output[0]}"', self.STALE_CLEAR_LINES["kraken2_build"])
        self.assertIn('"{output[0]}"',
                      self.STALE_CLEAR_LINES["pangolin_updatedata"])
        shell = RULES["untar_kraken2_db"]["shell"]
        lines = [line.strip() for line in shell.splitlines()]
        self.assertIn('out="{output[0]}"', lines)
        self.assertIn('in="{input[0]}"', lines)
        self.assertIn('rm -rf -- "$out"', lines)
        guard_idx = next(
            i for i, line in enumerate(lines)
            if line.startswith('case "$in_rel" in')
        )
        self.assertLess(guard_idx, lines.index('rm -rf -- "$out"'))
        self.assertIn("refusing to clear output directory", shell)

    def test_stale_guard_removal_mutation_is_detected(self):
        for name, line in self.STALE_CLEAR_LINES.items():
            shell = RULES[name]["shell"]
            mutated = shell.replace(line + "\n", "", 1)
            self.assertNotEqual(mutated, shell, name)
            self.assertNotIn(line, [text.strip() for text in
                                    mutated.splitlines()], name)
            mutated_rules = dict(RULES)
            mutated_rules[name] = dict(RULES[name], shell=mutated)
            with self.assertRaises(AssertionError, msg=name):
                self._assert_stale_guards_present_before_tools(mutated_rules)


class UsabilityDocumentationTests(unittest.TestCase):
    """Guards for the usability PR's output-root, recipe, and scratch claims."""

    def test_output_root_docs_match_rule_declarations(self):
        out_dir_rules, workdir_rules, other_config_rules = [], [], []
        for name, rule in RULES.items():
            outs = rule.get("output", [])
            if any("{config.out_dir}" in out for out in outs):
                out_dir_rules.append(name)
            elif all("{config." not in out for out in outs):
                workdir_rules.append(name)
            else:
                other_config_rules.append(name)
        self.assertEqual(sorted(out_dir_rules), [
            "fastqc_primers", "fastqc_raw", "fastqc_trim",
            "multiqc", "multiqc_nanopore",
        ])
        self.assertEqual(len(workdir_rules), 109)
        self.assertEqual(other_config_rules, ["freyja_update"])
        self.assertEqual(
            len(out_dir_rules) + len(workdir_rules) + len(other_config_rules),
            len(RULES),
        )
        # README must not claim universal out_dir coverage.
        self.assertNotIn("Everything lands under `out_dir`", README)
        self.assertNotIn("all results are written directly under `out_dir`", README)
        self.assertIn("Only 5 of the 115 rules honor", README)
        self.assertIn("109 declare workflow-relative outputs", README)
        self.assertIn("`freyja_update` writes under `freyja_db_name`", README)
        self.assertIn("only relocates the FastQC and MultiQC outputs", README)
        out_row = next(
            line for line in README.splitlines()
            if line.startswith("| `out_dir` |")
        )
        self.assertIn("only the 5 rules that honor it", out_row)
        self.assertIn("The other 110 rules ignore it", out_row)
        for rule in out_dir_rules:
            self.assertIn(f"`{rule}`", out_row, rule)
        for path in ("results/", "fastp/", "kraken2/", "variants/", "assembly/",
                     "reference/", "qc/", "pycoqc/", "nanoplot/", "fastq/"):
            self.assertIn(path, README, path)
        disk = next(
            req for req in METADATA["installation"]["requirements"]
            if req.startswith("disk:")
        )
        self.assertNotIn("results under out_dir", disk)
        self.assertIn("109 of 115 rules", disk)
        self.assertIn("freyja_update writes under freyja_db_name", disk)
        self.assertIn("only the 5 FastQC/MultiQC rules", disk)

    def test_nanopore_recipe_includes_real_overrides_and_samples(self):
        section = README.split("**Nanopore cohort.**", 1)[1]
        section = section.split("ONT reads must be basecalled", 1)[0]
        blocks = re.findall(r"```bash\n(.*?)```", section, re.S)
        self.assertEqual(len(blocks), 1)
        block = blocks[0]
        dry_part, run_part = block.split("oxo-flow run", 1)
        self.assertTrue(dry_part.lstrip().startswith("oxo-flow dry-run"))
        for token in (
            "--samples @samples.tsv",
            "--arg pango_database=/data/pangolin_db",
            "--arg freyja_barcodes=/data/freyja_barcodes.csv",
            "--arg freyja_lineages=/data/freyja_lineages.json",
        ):
            self.assertEqual(dry_part.count(token), 1, f"nanopore dry-run missing {token}")
            self.assertEqual(run_part.count(token), 1, f"nanopore run missing {token}")
        self.assertIn("Pangolin and Freyja are active on the nanopore branch", README)

    def test_readme_scratch_and_fail_reporting_claims_match_rules(self):
        strict = sum(
            1 for rule in RULES.values()
            if "set -euo pipefail" in rule.get("shell", "")
        )
        scratch = sum(
            1 for rule in RULES.values()
            if "mktemp -d" in rule.get("shell", "")
            and "trap " in rule.get("shell", "")
            and "EXIT" in rule.get("shell", "")
        )
        self.assertEqual(strict, len(RULES))
        self.assertEqual(scratch, 107)
        flat_readme = re.sub(r"\s+", " ", README)
        self.assertIn(
            f"{scratch} of {len(RULES)} use per-run `mktemp -d` scratch with an `EXIT` trap",
            flat_readme,
        )
        self.assertNotIn(
            f"All {len(RULES)} rule shells use strict `set -euo pipefail`, per-run `mktemp -d`",
            flat_readme,
        )
        self.assertIsNone(re.search(r"fail[-_ ]trimmed", README, re.IGNORECASE))
        self.assertIsNone(re.search(r"fail[-_ ]trimmed", WORKFLOW_TEXT, re.IGNORECASE))
        self.assertIn("fail_mapped_reads_mqc.tsv", README)
        self.assertIn("fail_mapped_samples_mqc.tsv", README)


def optional_any_anchor_problems(workflow):
    """Return violations of the optional-any static-anchor contract."""
    problems = []
    rules = {r["name"]: r for r in workflow.get("rules", [])}
    optional_any = sorted(n for n, r in rules.items() if r.get("optional") == "any")
    expected = ["additional_annotation", "variants_long_table",
                "variants_long_table_bcftools"]
    if optional_any != expected:
        problems.append(f"optional-any rules changed: {optional_any}")
    for name in optional_any:
        rule = rules[name]
        inputs = rule.get("input", [])
        if not inputs or inputs[-1] != "scripts/make_variants_long_table.py":
            problems.append(
                f"{name}: scripts/make_variants_long_table.py must be the last input "
                "(static anchor for oxo-flow #1667; keeps input[0..N] staging indices)")
        if "scripts/make_variants_long_table.py" not in rule.get("shell", ""):
            problems.append(f"{name}: shell does not execute the anchored script")
    return problems


class OptionalAnyAnchorTests(unittest.TestCase):
    """Engine 0.38 (#1667) marks optional=any rules skipped at plan time when
    their only inputs come from in-plan producers. Each of the three
    long-table rules declares the real builder script it executes as its last
    input, which exists on disk at plan time and therefore keeps the rule
    scheduled while preserving the optional pangolin/snpsift globs."""

    def test_optional_any_rules_anchor_real_script_input(self):
        self.assertEqual(optional_any_anchor_problems(WORKFLOW), [])

    def test_anchor_removal_mutation_is_detected(self):
        text = WORKFLOW_TEXT.replace(
            '    "scripts/make_variants_long_table.py",\n', "", 1)
        self.assertNotEqual(text, WORKFLOW_TEXT, "anchor text not found for mutation")
        mutated = tomllib.loads(text)
        problems = optional_any_anchor_problems(mutated)
        self.assertTrue(any("variants_long_table" in p for p in problems),
                        f"anchor-removal mutation not caught: {problems}")


if __name__ == "__main__":
    unittest.main()
