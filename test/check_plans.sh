#!/usr/bin/env bash
# Engine-level branch matrix and expanded-command checks.
# Usage: OXO=oxo-flow bash test/check_plans.sh
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}

tmpdir=$(mktemp -d "${TMPDIR:-/tmp}/viralrecon-plans.XXXXXX")
cleanup() { rm -rf "$tmpdir" test_plan_$$_*.oxoflow; }
trap cleanup EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }

plan() {
    local name=$1; shift
    local out="$tmpdir/$name.plan"
    "$OXO" dry-run main.oxoflow --samples first:1 "$@" > "$out" 2>&1 \
        || { cat "$out"; fail "dry-run failed for $name"; }
    if grep -Eqi '(^|[[:space:]])error:' "$out"; then
        cat "$out"; fail "dry-run reported an error for $name"
    fi
    if grep -q "optional inputs missing" "$out"; then
        cat "$out"
        fail "optional-any rule skipped on a clean tree (oxo-flow #1667 boundary) for $name"
    fi
    echo "$out"
}

rule_line() {
    local file=$1 rule=$2
    grep -E "^[[:space:]]*[0-9]+\. (${rule}|${rule}_cohort_S1)[[:space:]]+\[" "$file" | head -n 1 || true
}

assert_plan() {
    local file=$1 rule=$2 expected=$3
    local line
    line=$(rule_line "$file" "$rule")
    [ -n "$line" ] || fail "rule ${rule} missing from plan $(basename "$file")"
    case "$expected" in
        run)
            grep -q '\[run:' <<< "$line" || fail "${rule} expected run: ${line}" ;;
        skip)
            grep -q '\[skip' <<< "$line" || fail "${rule} expected skip: ${line}" ;;
        *) fail "bad expected state ${expected}" ;;
    esac
}

variant_copy() {
    local name=$1; shift
    local dst="test_plan_$$_${name}.oxoflow"
    sed "$@" main.oxoflow > "$dst"
    printf '%s\n' "$dst"
}

debug_rule() {
    local wf=$1 rule=$2
    "$OXO" debug "$wf" -r "$rule" > "$tmpdir/debug.txt" 2>&1 \
        || { cat "$tmpdir/debug.txt"; fail "debug failed for ${rule} in ${wf}"; }
    if grep -Eq '\{(sample|threads|config\.[A-Za-z0-9_]+|input|output)(\[[0-9]+\])?\}' "$tmpdir/debug.txt"; then
        grep -En '\{(sample|threads|config\.[A-Za-z0-9_]+|input|output)(\[[0-9]+\])?\}' "$tmpdir/debug.txt" | head
        fail "unexpanded placeholder in debug for ${rule}"
    fi
}

echo "==> plan: default"
p=$(plan default)
assert_plan "$p" fastp run
assert_plan "$p" fastqc_trim run
assert_plan "$p" kraken2 run
assert_plan "$p" align_bowtie2 run
assert_plan "$p" assembly_kraken2_reads run
assert_plan "$p" freyja_variants run
assert_plan "$p" freyja_demix run
assert_plan "$p" freyja_boot run
assert_plan "$p" freyja_demix_updated skip
assert_plan "$p" freyja_boot_updated skip
assert_plan "$p" freyja_update skip
assert_plan "$p" prepare_primer_fasta run
assert_plan "$p" cutadapt run
assert_plan "$p" mosdepth_genome run
assert_plan "$p" plot_mosdepth_genome run
assert_plan "$p" mosdepth_amplicon run
assert_plan "$p" plot_mosdepth_amplicon run
assert_plan "$p" variants_long_table run
assert_plan "$p" multiqc run
assert_plan "$p" multiqc_nanopore skip
assert_plan "$p" call_variants_ivar run
assert_plan "$p" consensus_call run
assert_plan "$p" fastp_passthrough skip
assert_plan "$p" align_bowtie2_hostfiltered skip
assert_plan "$p" assembly_fastq skip
assert_plan "$p" nanopore_variants_reads_raw skip
assert_plan "$p" nanopore_variants_reads_kraken2 skip
assert_plan "$p" artic_minion skip
assert_plan "$p" build_snpeff_db_additional skip
assert_plan "$p" additional_annotation skip
assert_plan "$p" assemble_unicycler skip
assert_plan "$p" assemble_minia skip
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db run
assert_plan "$p" make_blast_db run
assert_plan "$p" bandage run
assert_plan "$p" quast_assembly run
assert_plan "$p" abacas run
assert_plan "$p" plot_base_density run
assert_plan "$p" bandage_unicycler skip
assert_plan "$p" quast_assembly_unicycler skip
assert_plan "$p" quast_assembly_minia skip
assert_plan "$p" abacas_unicycler skip
assert_plan "$p" abacas_minia skip
assert_plan "$p" gunzip_fasta skip
assert_plan "$p" gunzip_gff skip
assert_plan "$p" gunzip_primer_bed skip
assert_plan "$p" stage_fasta run
assert_plan "$p" stage_gff run
assert_plan "$p" stage_primer_bed run
assert_plan "$p" route_pre_markdup_trimmed run
assert_plan "$p" route_pre_markdup_untrimmed skip
assert_plan "$p" route_analysis_markdup skip
assert_plan "$p" route_analysis_plain run
assert_plan "$p" markduplicates skip
assert_plan "$p" save_mpileup_ivar skip
assert_plan "$p" save_mpileup_bcftools skip
assert_plan "$p" barcode_read_count skip
assert_plan "$p" guppyplex_qc skip
assert_plan "$p" barcode_qc_manifest skip
assert_plan "$p" untar_kraken2_db run
assert_plan "$p" kraken2_build skip
assert_plan "$p" get_primer_fasta run
assert_plan "$p" build_bowtie2_index run
assert_plan "$p" mosdepth_genome_wgs skip
assert_plan "$p" pangolin_updatedata skip
assert_plan "$p" nextclade_clade_mqc run

echo "==> plan: unicycler and minia assembly outputs"
p=$(plan assemblers_unicycler --arg assemblers=unicycler)
assert_plan "$p" abacas_unicycler run
assert_plan "$p" abacas_minia skip
assert_plan "$p" quast_assembly_minia skip
assert_plan "$p" bandage_unicycler run
assert_plan "$p" quast_assembly_unicycler run
assert_plan "$p" bandage skip
assert_plan "$p" quast_assembly skip
assert_plan "$p" abacas skip
p=$(plan assemblers_minia --arg assemblers=minia)
assert_plan "$p" abacas_minia run
assert_plan "$p" quast_assembly_minia run
assert_plan "$p" abacas_unicycler skip
assert_plan "$p" bandage skip
assert_plan "$p" bandage_unicycler skip
assert_plan "$p" quast_assembly skip
assert_plan "$p" quast_assembly_unicycler skip
assert_plan "$p" abacas skip
echo "==> plan: combined assembler selections"
p=$(plan assemblers_spades_unicycler --arg assemblers=spades,unicycler)
for rule in bandage bandage_unicycler quast_assembly quast_assembly_unicycler abacas abacas_unicycler; do
    assert_plan "$p" "$rule" run
done
for rule in quast_assembly_minia abacas_minia; do
    assert_plan "$p" "$rule" skip
done
p=$(plan assemblers_all --arg assemblers=spades,unicycler,minia)
for rule in bandage bandage_unicycler quast_assembly quast_assembly_unicycler quast_assembly_minia abacas abacas_unicycler abacas_minia; do
    assert_plan "$p" "$rule" run
done

echo "==> plan: reference-build and assembly gate flags"
p=$(plan skip_snpeff --arg skip_snpeff=true)
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db skip
assert_plan "$p" make_blast_db run
p=$(plan skip_variants_build --arg skip_variants=true)
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db skip
assert_plan "$p" make_blast_db run
p=$(plan skip_blast --arg skip_blast=true)
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db run
assert_plan "$p" make_blast_db skip
p=$(plan skip_assembly --arg skip_assembly=true)
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db run
for rule in make_blast_db bandage bandage_unicycler quast_assembly quast_assembly_unicycler quast_assembly_minia abacas abacas_unicycler abacas_minia; do
    assert_plan "$p" "$rule" skip
done
p=$(plan skip_abacas --arg skip_abacas=true)
for rule in abacas abacas_unicycler abacas_minia; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" bandage run
assert_plan "$p" quast_assembly run
p=$(plan skip_bandage --arg skip_bandage=true)
for rule in bandage bandage_unicycler; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" quast_assembly run
assert_plan "$p" abacas run
p=$(plan skip_assembly_quast --arg skip_assembly_quast=true)
for rule in quast_assembly quast_assembly_unicycler quast_assembly_minia; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" bandage run
assert_plan "$p" abacas run
p=$(plan skip_consensus --arg skip_consensus=true)
assert_plan "$p" plot_base_density skip
p=$(plan skip_consensus_plots --arg skip_consensus_plots=true)
assert_plan "$p" plot_base_density skip

echo "==> plan: skip_fastp=true"
p=$(plan skip_fastp --arg skip_fastp=true)
assert_plan "$p" cat_fastq run
assert_plan "$p" fastqc_raw run
assert_plan "$p" fastp_passthrough run
assert_plan "$p" kraken2 run
assert_plan "$p" align_bowtie2 run
assert_plan "$p" assembly_kraken2_reads run
assert_plan "$p" fastp skip
assert_plan "$p" fastqc_trim skip
assert_plan "$p" align_bowtie2_hostfiltered skip

echo "==> plan: kraken2_variants_host_filter=true (default assembly host filter)"
p=$(plan hostfilter --arg kraken2_variants_host_filter=true)
assert_plan "$p" kraken2 run
assert_plan "$p" align_bowtie2_hostfiltered run
assert_plan "$p" assembly_kraken2_reads run
assert_plan "$p" align_bowtie2 skip
assert_plan "$p" assembly_fastq skip

echo "==> plan: variants host filter on, assembly host filter off"
p=$(plan hostfilter_noasm --arg kraken2_variants_host_filter=true --arg kraken2_assembly_host_filter=false)
assert_plan "$p" align_bowtie2_hostfiltered run
assert_plan "$p" assembly_fastq run
assert_plan "$p" align_bowtie2 skip
assert_plan "$p" assembly_kraken2_reads skip

echo "==> plan: skip_kraken2=true overrides host-filter routing"
p=$(plan skipk2 --arg skip_kraken2=true --arg kraken2_variants_host_filter=true)
assert_plan "$p" align_bowtie2 run
assert_plan "$p" assembly_fastq run
assert_plan "$p" kraken2 skip
assert_plan "$p" align_bowtie2_hostfiltered skip
assert_plan "$p" assembly_kraken2_reads skip

echo "==> plan: skip_fastp + host filter"
p=$(plan skipfastp_hostfilter --arg skip_fastp=true --arg kraken2_variants_host_filter=true)
assert_plan "$p" fastp_passthrough run
assert_plan "$p" kraken2 run
assert_plan "$p" align_bowtie2_hostfiltered run
assert_plan "$p" fastp skip
assert_plan "$p" align_bowtie2 skip

echo "==> plan: primer branches"
p=$(plan threeprime --arg threeprime_adapters=true)
assert_plan "$p" prepare_primer_fasta run
assert_plan "$p" cutadapt run
p=$(plan skip_noninternal --arg skip_noninternal_primers=true)
assert_plan "$p" prepare_primer_fasta run
assert_plan "$p" cutadapt run

echo "==> plan: additional_annotation"
p=$(plan addannot --arg additional_annotation=reference/genome.gff)
assert_plan "$p" build_snpeff_db_additional run
assert_plan "$p" additional_annotation run

echo "==> plan: skip_pangolin=true keeps long tables reachable"
p=$(plan skip_pangolin --arg skip_pangolin=true)
assert_plan "$p" variants_long_table run
assert_plan "$p" pangolin skip
assert_plan "$p" pangolin_run_updated skip

echo "==> plan: Freyja updated branch and skip flags"
p=$(plan freyja_updated --arg freyja_barcodes= --arg freyja_lineages=)
assert_plan "$p" freyja_update run
assert_plan "$p" freyja_demix_updated run
assert_plan "$p" freyja_boot_updated run
assert_plan "$p" freyja_demix skip
assert_plan "$p" freyja_boot skip
p=$(plan updated_skip_boot --arg freyja_barcodes= --arg freyja_lineages= --arg skip_freyja_boot=true)
assert_plan "$p" freyja_demix_updated run
assert_plan "$p" freyja_boot_updated skip
p=$(plan updated_skip_freyja --arg freyja_barcodes= --arg freyja_lineages= --arg skip_freyja=true)
assert_plan "$p" freyja_update skip
assert_plan "$p" freyja_demix_updated skip
assert_plan "$p" freyja_boot_updated skip
p=$(plan skip_freyja --arg skip_freyja=true)
for rule in freyja_variants freyja_variants_wgs freyja_variants_nanopore freyja_demix freyja_boot freyja_demix_updated freyja_boot_updated freyja_update; do
    assert_plan "$p" "$rule" skip
done
p=$(plan skip_freyja_boot --arg skip_freyja_boot=true)
assert_plan "$p" freyja_demix run
assert_plan "$p" freyja_boot skip
p=$(plan np_freyja_updated --arg platform=nanopore --arg freyja_barcodes= --arg freyja_lineages=)
assert_plan "$p" freyja_variants_nanopore run
assert_plan "$p" freyja_demix_updated run
assert_plan "$p" freyja_boot_updated run
assert_plan "$p" freyja_demix skip
assert_plan "$p" freyja_boot skip
p=$(plan np_updated_skip_boot --arg platform=nanopore --arg freyja_barcodes= --arg freyja_lineages= --arg skip_freyja_boot=true)
assert_plan "$p" freyja_demix_updated run
assert_plan "$p" freyja_boot_updated skip

echo "==> plan: nanopore default"
p=$(plan np --arg platform=nanopore)
for rule in barcode_qc_manifest artic_guppyplex kraken2_nanopore nanopore_variants_reads_raw artic_minion vcfuniq_nanopore filter_bam_samtools_nanopore mosdepth_genome_nanopore mosdepth_amplicon_nanopore plot_mosdepth_genome_nanopore plot_mosdepth_amplicon_nanopore freyja_variants_nanopore freyja_demix freyja_boot nanoplot collapse_primers; do
    assert_plan "$p" "$rule" run
done
assert_plan "$p" freyja_demix_updated skip
assert_plan "$p" freyja_boot_updated skip
assert_plan "$p" multiqc_nanopore run
assert_plan "$p" multiqc skip
assert_plan "$p" nanopore_variants_reads_kraken2 skip
for rule in fastp fastp_passthrough align_bowtie2 align_bowtie2_hostfiltered assembly_fastq assembly_kraken2_reads prepare_primer_fasta cutadapt get_primer_fasta build_bowtie2_index assemble_spades assemble_unicycler assemble_minia plasmidid bandage_unicycler call_variants_bcftools call_variants_bcftools_wgs variants_long_table_bcftools; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" prepare_genome run
assert_plan "$p" build_snpeff_db run
for rule in make_blast_db bandage bandage_unicycler quast_assembly quast_assembly_unicycler quast_assembly_minia abacas abacas_unicycler abacas_minia; do
    assert_plan "$p" "$rule" skip
done

echo "==> plan: nanopore host filter / skip kraken2"
p=$(plan np_hf --arg platform=nanopore --arg kraken2_variants_host_filter=true)
assert_plan "$p" kraken2_nanopore run
assert_plan "$p" nanopore_variants_reads_kraken2 run
assert_plan "$p" artic_minion run
assert_plan "$p" nanopore_variants_reads_raw skip
p=$(plan np_skipk2 --arg platform=nanopore --arg skip_kraken2=true --arg kraken2_variants_host_filter=true)
assert_plan "$p" nanopore_variants_reads_raw run
assert_plan "$p" artic_minion run
assert_plan "$p" kraken2_nanopore skip
assert_plan "$p" nanopore_variants_reads_kraken2 skip

echo "==> plan: nanopore assemblers stay off; skip_mosdepth/skip_variants"
p=$(plan np_unicycler --arg platform=nanopore --arg assemblers=unicycler)
for rule in assemble_spades assemble_unicycler assemble_minia bandage_unicycler quast_assembly_unicycler plasmidid plasmidid_unicycler bandage quast_assembly abacas abacas_unicycler abacas_minia quast_assembly_minia; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" artic_minion run
p=$(plan np_skipvars --arg platform=nanopore --arg skip_variants=true --arg skip_mosdepth=true)
assert_plan "$p" artic_minion run
assert_plan "$p" collapse_primers skip
assert_plan "$p" mosdepth_genome_nanopore skip
assert_plan "$p" mosdepth_amplicon_nanopore skip
assert_plan "$p" plot_mosdepth_genome_nanopore skip
assert_plan "$p" plot_mosdepth_amplicon_nanopore skip
# Upstream gates the nanopore mosdepth chain on !skip_mosdepth only; with
# skip_variants=true and skip_mosdepth=false both mosdepth and plots still run.
p=$(plan np_skipvars_only --arg platform=nanopore --arg skip_variants=true)
for rule in mosdepth_genome_nanopore mosdepth_amplicon_nanopore plot_mosdepth_genome_nanopore plot_mosdepth_amplicon_nanopore; do
    assert_plan "$p" "$rule" run
done
# Illumina gates the mosdepth chain on !skip_variants && !skip_mosdepth.
p=$(plan ill_skip_variants --arg skip_variants=true)
for rule in mosdepth_genome mosdepth_amplicon plot_mosdepth_genome plot_mosdepth_amplicon build_bowtie2_index mosdepth_genome_wgs; do
    assert_plan "$p" "$rule" skip
done
p=$(plan ill_skip_mosdepth --arg skip_mosdepth=true)
for rule in mosdepth_genome mosdepth_amplicon plot_mosdepth_genome plot_mosdepth_amplicon; do
    assert_plan "$p" "$rule" skip
done

echo "==> plan: variant/consensus caller branches"
p=$(plan bcftools --arg variant_caller=bcftools)
for rule in call_variants_bcftools norm_vcf_bcftools consensus_filter_bcftools consensus_call variants_long_table_bcftools; do
    assert_plan "$p" "$rule" run
done
for rule in call_variants_ivar consensus_filter variants_long_table; do
    assert_plan "$p" "$rule" skip
done
p=$(plan ivar_consensus --arg consensus_caller=ivar)
assert_plan "$p" consensus_ivar run
assert_plan "$p" consensus_call skip
assert_plan "$p" consensus_filter skip
p=$(plan metagenomic --arg protocol=metagenomic)
for rule in call_variants_bcftools_wgs norm_vcf_bcftools consensus_filter_bcftools consensus_call_wgs variants_long_table_bcftools mosdepth_genome_wgs; do
    assert_plan "$p" "$rule" run
done
for rule in call_variants_bcftools call_variants_ivar cutadapt prepare_primer_fasta get_primer_fasta mosdepth_genome mosdepth_amplicon; do
    assert_plan "$p" "$rule" skip
done
p=$(plan metagenomic_skip_mosdepth --arg protocol=metagenomic --arg skip_mosdepth=true)
assert_plan "$p" mosdepth_genome_wgs skip
p=$(plan metagenomic_skip_variants --arg protocol=metagenomic --arg skip_variants=true)
assert_plan "$p" mosdepth_genome_wgs skip
p=$(plan np_bcftools --arg platform=nanopore --arg variant_caller=bcftools)
for rule in call_variants_bcftools call_variants_bcftools_wgs norm_vcf_bcftools variants_long_table_bcftools variants_long_table; do
    assert_plan "$p" "$rule" skip
done
assert_plan "$p" artic_minion run

gzip -c reference/fixtures/genome.fa > "$tmpdir/genome.fa.gz"
gzip -c reference/fixtures/genome.gff > "$tmpdir/genome.gff.gz"
gzip -c reference/fixtures/primers.bed > "$tmpdir/primers.bed.gz"
printf '>altchr\nACGTACGT\n' > "$tmpdir/custom.fa"
printf '##gff-version 3\naltchr\tx\tgene\t1\t4\t.\t+\t.\tID=g1\n' > "$tmpdir/custom.gtf"
printf 'altchr\t0\t4\tp1\t0\t+\n' > "$tmpdir/custom.bed"
echo "==> plan: reference staging, routing and gated rules"
p=$(plan custom_refs --arg fasta="$tmpdir/custom.fa" --arg gff="$tmpdir/custom.gtf" --arg primer_bed="$tmpdir/custom.bed")
assert_plan "$p" stage_fasta run
assert_plan "$p" stage_gff run
assert_plan "$p" stage_primer_bed run
assert_plan "$p" gunzip_fasta skip
assert_plan "$p" build_snpeff_db run
p=$(plan gzrefs --arg fasta="$tmpdir/genome.fa.gz" --arg gff="$tmpdir/genome.gff.gz" --arg primer_bed="$tmpdir/primers.bed.gz" --arg fasta_ends_gz=true --arg gff_ends_gz=true --arg primer_bed_ends_gz=true)
assert_plan "$p" gunzip_fasta run
assert_plan "$p" gunzip_gff run
assert_plan "$p" gunzip_primer_bed run
assert_plan "$p" stage_fasta skip
assert_plan "$p" stage_gff skip
assert_plan "$p" stage_primer_bed skip
p=$(plan skip_ivar_trim --arg skip_ivar_trim=true)
if grep -q "unreachable — its upstream is when-gated false" "$p"; then
    grep "unreachable — its upstream is when-gated false" "$p"
    fail "skip_ivar_trim=true left downstream rules unreachable"
fi
for rule in route_pre_markdup_untrimmed route_analysis_plain call_variants_ivar consensus_call snpeff_ann pangolin nextclade plot_base_density freyja_variants freyja_demix freyja_boot mosdepth_genome mosdepth_amplicon plot_mosdepth_genome plot_mosdepth_amplicon picard_metrics; do
    assert_plan "$p" "$rule" run
done
for rule in ivar_trim bam_sort_index_trimmed route_pre_markdup_trimmed route_analysis_markdup call_variants_bcftools consensus_ivar; do
    assert_plan "$p" "$rule" skip
done
p=$(plan skip_ivar_trim_bcftools_ivar --arg skip_ivar_trim=true --arg variant_caller=bcftools --arg consensus_caller=ivar)
for rule in route_pre_markdup_untrimmed route_analysis_plain call_variants_bcftools consensus_ivar; do
    assert_plan "$p" "$rule" run
done
for rule in ivar_trim bam_sort_index_trimmed route_pre_markdup_trimmed route_analysis_markdup call_variants_ivar consensus_call; do
    assert_plan "$p" "$rule" skip
done
p=$(plan markduplicates_enabled --arg skip_markduplicates=false)
assert_plan "$p" markduplicates run
assert_plan "$p" route_analysis_markdup run
assert_plan "$p" route_analysis_plain skip
assert_plan "$p" route_pre_markdup_trimmed run
assert_plan "$p" call_variants_ivar run
p=$(plan save_mpileup_ivar --arg save_mpileup=true)
assert_plan "$p" save_mpileup_ivar run
assert_plan "$p" save_mpileup_bcftools skip
p=$(plan save_mpileup_bcftools --arg variant_caller=bcftools --arg save_mpileup=true)
assert_plan "$p" save_mpileup_bcftools run
assert_plan "$p" save_mpileup_ivar skip
assert_plan "$p" call_variants_bcftools run
p=$(plan nanopore_barcode_filters --arg platform=nanopore)
assert_plan "$p" barcode_read_count run
assert_plan "$p" barcode_qc_manifest run
assert_plan "$p" guppyplex_qc run
assert_plan "$p" artic_guppyplex run
assert_plan "$p" artic_minion run
p=$(plan k2build --arg kraken2_db=)
assert_plan "$p" untar_kraken2_db skip
assert_plan "$p" kraken2_build run
p=$(plan pangolin_staged)
assert_plan "$p" pangolin_updatedata skip
assert_plan "$p" pangolin run
assert_plan "$p" pangolin_run_updated skip
p=$(plan pangolin_updated --arg pango_database=)
assert_plan "$p" pangolin_updatedata run
assert_plan "$p" pangolin skip
assert_plan "$p" pangolin_run_updated run
p=$(plan skip_nextclade --arg skip_nextclade=true)
assert_plan "$p" nextclade_clade_mqc skip
assert_plan "$p" nextclade skip
assert_plan "$p" get_nextclade_dataset skip
p=$(plan skip_cutadapt --arg skip_cutadapt=true)
assert_plan "$p" get_primer_fasta skip
assert_plan "$p" cutadapt skip

echo "==> debug: expanded commands and resolved inputs"
debug_rule main.oxoflow align_bowtie2_cohort_S1
grep -q 'fastp/S1_1.fastp.fastq.gz' "$tmpdir/debug.txt" || fail "default align input is not canonical trimmed path"
debug_rule main.oxoflow artic_minion_cohort_S1
grep -q 'fastq/S1.variants.fastq.gz' "$tmpdir/debug.txt" || fail "artic_minion not using routed variant reads"
grep -q 'reference/primers.bed' "$tmpdir/debug.txt" || fail "artic_minion not using raw primer bed"
if grep -q 'primers.collapsed.bed' "$tmpdir/debug.txt"; then fail "artic_minion still uses collapsed bed"; fi

wf=$(variant_copy hostfilter -e 's/^kraken2_variants_host_filter = false$/kraken2_variants_host_filter = true/')
debug_rule "$wf" align_bowtie2_hostfiltered_cohort_S1
grep -q 'kraken2/S1.unclassified_1.fastq.gz' "$tmpdir/debug.txt" || fail "hostfiltered align input not kraken2 unclassified"
wf2=$(variant_copy skipfastp -e 's/^skip_fastp = false$/skip_fastp = true/')
debug_rule "$wf2" fastp_passthrough_cohort_S1
grep -q 'fastp/S1_1.fastq.gz' "$tmpdir/debug.txt" || fail "fastp_passthrough does not consume raw cat_fastq output"
wf3=$(variant_copy addannot -e 's|^additional_annotation = ""$|additional_annotation = "reference/genome.gff"|')
debug_rule "$wf3" build_snpeff_db_additional
grep -q 'reference/genome.gff' "$tmpdir/debug.txt" || fail "additional annotation path not expanded"
if grep -q '\$PWD/\.\./reference\|\.tmp/reference' "$tmpdir/debug.txt"; then
    fail "build_snpeff_db_additional still contains wrong relative path"
fi
grep -q 'gtf22' "$tmpdir/debug.txt" || fail "build_snpeff_db_additional missing GTF dispatch"
debug_rule "$wf3" additional_annotation
grep -q 'reference/snpeff_db_additional' "$tmpdir/debug.txt" || fail "additional_annotation not wired to DB input"

echo "PASS: plans"
