# oxo-flow-viralrecon — Viral assembly and intrahost variant calling for Illumina and Oxford Nanopore amplicon data

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> ⇄ Official port of [`nf-core/viralrecon`](https://github.com/nf-core/viralrecon) @ `3.0.0` — same tools, same versions, same commands. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-viralrecon/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-viralrecon/actions/workflows/ci.yml)

This workflow turns paired-end Illumina amplicon reads (or Oxford Nanopore
barcode reads — see the nanopore section below) into a complete viral
genomics report: read QC and trimming (FastQC, fastp), host-sequence removal
(Kraken2), alignment to a user-provided reference genome (Bowtie2), primer
trimming (iVar), intrahost variant calling and annotation (iVar → snpEff /
SnpSift), consensus building with low-coverage masking (bcftools), lineage
assignment and deconvolution (Pangolin, Nextclade, Freyja), de novo assembly
with QC (Cutadapt → SPAdes / Unicycler / minia → Bandage / BLAST / QUAST /
ABACAS / plasmidID — any comma-separated combination), and a single
MultiQC report tying everything together. The repository ships a tiny
end-to-end fixture (2 samples, 1000 read pairs each, a 6 kb SARS-CoV-2-like
reference, and stub Kraken2/Pangolin/Freyja databases) so the workflow can be
exercised without fetching reference data; the only network step on the
default path is the Nextclade dataset download, which `config.nextclade_dataset`
can point at a local copy (see Reference data). Point the `[config]` keys at
your own data to use it for real.

## Installation

### 1. Install oxo-flow

Requires oxo-flow >= 0.17.0 (the fastp empty-reads gates use the `when`
runtime functions shipped in 0.17.0).

Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz https://github.com/Traitome/oxo-flow/releases/latest/download/oxo-flow-latest-x86_64-unknown-linux-gnu.tar.gz
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternative via conda: `conda install -c bioconda oxo-flow-cli` (note: the
conda package may lag behind releases; other platform binaries are on the
[releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-viralrecon.git
cd oxo-flow-viralrecon
```

### 3. Requirements

**(a) Reference data** — the workflow takes every reference as a local file;
the files shipped in `reference/` are test fixtures, so replace them with real
data before running:

- reference genome FASTA (`config.fasta`, default `reference/genome.fa`) and
  annotation GFF (`config.gff`, default `reference/genome.gff`) — uncompressed,
  or set `fasta_ends_gz` / `gff_ends_gz` to run the gunzip steps first
- primer scheme BED (`config.primer_bed`, default `reference/primers.bed`) for
  the amplicon protocol
- Kraken2 host-removal database as a tar.gz (`config.kraken2_db`, default
  `reference/kraken2_db.tar.gz`)
- Pangolin data directory (`config.pango_database`) and Freyja barcodes /
  lineages CSVs (`config.freyja_barcodes` / `config.freyja_lineages`)
- Nextclade dataset: downloaded automatically (`nextclade dataset get --name
  sars-cov-2 --tag 2024-10-17--16-48-48Z`) when `config.nextclade_dataset` is
  empty (the default). Set `config.nextclade_dataset` (or pass `--arg
  nextclade_dataset=/path/to/dataset`) to a pre-staged local dataset directory
  to copy it into `reference/nextclade_db` instead and skip the download; this
  is required on offline/air-gapped hosts (the live-test bench profile stages
  one under `refdata/`).
- paired-end Illumina FASTQs at `<raw_dir>/<sample>_R1.fastq.gz` and
  `<raw_dir>/<sample>_R2.fastq.gz` (`config.raw_dir`), or — with
  `platform = "nanopore"` — ONT reads as `<fastq_dir>/<barcode>XX/reads.fastq.gz`
  (`config.fastq_dir`) with sample→barcode mappings in `config.samples_list`
  (see the nanopore section)

**(b) Compute** — resource labels map 1:1 to the upstream `withLabel` profiles
(`process_single` 1c/6 GB, `process_low` 2c/12 GB, `process_medium` 6c/36 GB,
`process_high` 12c/72 GB); the heaviest rules need up to **12 CPUs / 72 GB per
rule**. The oxo-flow resource pool queues work rather than oversubscribing.

**(c) Tool delivery** — conda environments with pinned versions
(`envs/*.yaml`, conda-forge + bioconda channels, exact channel-qualified pins
mirroring the upstream module environment files; a transitive lockfile is not
committed — conda resolves the closure at env creation, the upstream nf-core
model). No containers. You need conda or mamba installed;
rules create and reuse the pinned environments from `envs/`.

## Usage

```bash
# validate, lint and dry-run the default configuration
./test/run.sh

# or by hand:
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow --samples first:1
oxo-flow run main.oxoflow --samples first:1
```

### Inputs

Upstream reads samples from a CSV samplesheet
(`sample,fastq_1,fastq_2,platform,protocol`); oxo-flow discovers samples from
the filesystem instead. Place paired-end FASTQ files at
`<raw_dir>/<sample>_R1.fastq.gz` and `<raw_dir>/<sample>_R2.fastq.gz` and set
`raw_dir` (default `test/fixtures/raw`, containing the fixture samples `S1`,
`S2`). Samples are listed in `[[sample_groups]]`.

Upstream can download its reference, primer scheme, Kraken2 database,
Pangolin data, Freyja barcodes and Nextclade dataset over the network
(profiles/genomes.config URLs, `KRAKEN2_BUILD`, `PANGOLIN_UPDATEDATA`,
`FREYJA_UPDATE`, `NEXTCLADE_DATASETGET`). The port mirrors every one of those
network steps under the same defaults: `get_nextclade_dataset` runs `nextclade
dataset get` on the default path (so a default full run needs network access),
while the `kraken2_build`, `freyja_update` and `pangolin_updatedata` rules are
opt-in by leaving `kraken2_db`, `freyja_barcodes`/`freyja_lineages` or
`pango_database` empty. All other reference inputs are local files, with
fixtures provided in the repository; on offline/air-gapped hosts point
`config.nextclade_dataset` at a pre-staged local dataset directory (see
Reference data) so no network access is needed. Reference files must be
uncompressed; set `fasta_ends_gz`, `gff_ends_gz` or `primer_bed_ends_gz` to
`true` to run the equivalent of the upstream `GUNZIP_*` steps first.

### Configuration

Upstream `params.*` are `[config]` keys with identical defaults:

| key | default | upstream param |
| --- | --- | --- |
| `fasta`, `gff`, `primer_bed` | `reference/genome.fa` etc. | `--fasta`, `--gff`, `--primer_bed` |
| `kraken2_db` | `reference/kraken2_db.tar.gz` | `--kraken2_db` |
| `kraken2_variants_host_filter` | `false` | `--kraken2_variants_host_filter` (illumina: `align_bowtie2_hostfiltered`; nanopore: `nanopore_variants_reads_kraken2`; default false matches upstream) |
| `kraken2_assembly_host_filter` | `true` | `--kraken2_assembly_host_filter` (`assembly_kraken2_reads` vs `assembly_fastq`) |
| `nextclade_dataset` | `""` (download the pinned dataset) | `--nextclade_dataset` (local dataset dir; empty downloads) |
| `nextclade_dataset_name` / `_tag` | `sars-cov-2` / `2024-10-17--16-48-48Z` | `--nextclade_dataset_name/_tag` (MN908947.3 genome config) |
| `pango_database` | `test/fixtures/refs/pangolin_db` | `--pango_database` |
| `freyja_barcodes` / `freyja_lineages` | fixture CSV / JSON files | `--freyja_barcodes` / `--freyja_lineages` (freyja boot parses the lineages file as the curated_lineages JSON, so it must stay JSON — the fixture CSV sibling is barcodes-side only) |
| `freyja_repeats` / `freyja_depthcutoff` | `100` / `0` | `--freyja_repeats` / `--freyja_depthcutoff` |
| `raw_dir` / `out_dir` | `test/fixtures/raw` / `results` | samplesheet / `--outdir` |
| `platform` / `protocol` | `illumina` / `amplicon` | `--platform` / `--protocol` |
| `variant_caller` / `consensus_caller` | `ivar` / `bcftools` | `--variant_caller` / `--consensus_caller` |
| `min_mapped_reads` | `1000` | `--min_mapped_reads` (per-sample drop ported as strict `>` when gates; reporting half in multiqc — see deviations) |
| `skip_fastp` | `false` | `--skip_fastp` (when `true`, fastp/fastqc_trim are skipped and `fastp_passthrough` stages the raw reads at the canonical trimmed paths so kraken2/align_bowtie2/assembly still run) |
| `min_contig_length` / `min_perc_contig_aligned` | `200` / `0.7` | `--min_contig_length` / `--min_perc_contig_aligned` |
| `assemblers` / `spades_mode` | `spades` / `rnaviral` | `--assemblers` / `--spades_mode` |
| `primer_left_suffix` / `primer_right_suffix` | `_LEFT` / `_RIGHT` | `--primer_left_suffix` / `--primer_right_suffix` |
| `threeprime_adapters` | `false` | `--threeprime_adapters` (cutadapt `-a/-A` when true; `-g/-G` default) |
| `skip_noninternal_primers` | `false` | `--skip_noninternal_primers` (`prepare_primer_fasta` passes `reference/primers.fa` through when true) |
| `min_guppyplex_reads` | `10` | `--min_guppyplex_reads` (`artic_minion` reads_count gate; fail-TSV reporting remains placeholder-header) |
| all `skip_*` keys | upstream defaults | `--skip_fastqc` etc. (markdup/plasmidid `true`) |
| `multiqc_title` | `""` | `--multiqc_title` |

### Outputs

Everything lands under `out_dir/results` (or the path given by `out_dir`),
mirroring the upstream publishDir layout:

```
results/
├── fastqc/{raw,trim}/                  FastQC reports (raw + fastp-trimmed)
├── fastp/                              fastp JSON/HTML/log per sample
├── kraken2/                            Kraken2 reports + host-filtered reads
├── variants/bowtie2/                   BAMs, logs, picard_metrics, mosdepth/{genome,amplicon}
├── variants/freyja/{variants,demix,bootstrap}/
├── variants/ivar/                      variant TSV/VCF, snpeff/, bcftools_stats/
├── variants/ivar/consensus/bcftools/   filtered VCF, consensus FASTA, quast.consensus,
│                                       pangolin/, nextclade/, base_qc/
├── variants/ivar/variants_long_table.csv
├── assembly/reads/                     canonical assembly input reads (fastp or Kraken2 route)
├── assembly/cutadapt/                  primer-trimmed reads, adapters.sub.fa, fastqc/
├── assembly/spades/rnaviral/           scaffolds/contigs/gfa (gzipped), bandage/,
│                                       blastn/, quast.spades/, abacas/, plasmidid/
├── assembly/unicycler/                 scaffolds/gfa (gzipped), bandage/, blastn/,
│                                       quast.unicycler/, abacas/, plasmidid/
├── assembly/minia/                     contigs/unitigs/h5, blastn/, quast.minia/,
│                                       abacas/, plasmidid/
└── multiqc/                            multiqc_report.html, multiqc_data/,
                                        summary_variants_metrics_mqc.csv,
                                        summary_assembly_metrics_mqc.csv (Illumina only)
```

## Source

- Upstream: [`nf-core/viralrecon`](https://github.com/nf-core/viralrecon) @
  tag `3.0.0` (commit
  `395079f1d24dce731ac22e03d7a5e71f110103fc`)
- Upstream license: MIT (preserved verbatim at
  [LICENSE.upstream](LICENSE.upstream))
- Created 2026-08-15; this workflow may lag behind upstream releases.
- Attribution details: [NOTICE.md](NOTICE.md)

## Fidelity

Every upstream process and subworkflow on the default path, and what happened
to it in this port:

| Upstream process (module) | Port rule | Notes |
| --- | --- | --- |
| CAT_FASTQ | `cat_fastq` | `cat` to `fastp/{sample}_{1,2}.fastq.gz` |
| FASTQC_RAW | `fastqc_raw` | same args; upstream input-rename step kept (reads symlinked to `{sample}_{1,2}.fastq.gz` before FastQC so output names match), then renamed into `results/fastqc/raw/` |
| FASTP | `fastp` / `fastp_passthrough` | `ext.args` baked in verbatim (cut_front/cut_tail/trim_poly_x/cut_mean_quality 30/...) + `--detect_adapter_for_pe`, `2>| >(tee log >&2)`; `save_trimmed_fail=true` adds upstream's `--failed_out {sample}.paired.fail.fastq.gz --unpaired1/2 {sample}_{1,2}.fail.fastq.gz` (off by default — empty placeholders); with `skip_fastp=true`, `fastp_passthrough` stages the raw `cat_fastq` reads at `fastp/{sample}_{1,2}.fastp.fastq.gz` (upstream `trim_reads = reads`; hardlink with copy fallback, gzip-validated) |
| FASTQC_TRIM | `fastqc_trim` | same args; upstream input-rename step kept (trimmed reads symlinked to `{sample}_{1,2}.fastq.gz` before FastQC), then renamed into `results/fastqc/trim/` |
| KRAKEN2_KRAKEN2 | `kraken2` | `--db` (local), `--report-zero-counts`, pigz of classified/unclassified pairs; gated on `skip_kraken2` + the fastp empty-reads drop (`config.skip_fastp || reads_count(...) > 0` when-gate) |
| (channel wiring) | `assembly_fastq` / `assembly_kraken2_reads` | route the selected assembly reads (fastp/raw trimmed path or Kraken2 unclassified pairs) into canonical `assembly/reads/{sample}_{1,2}.fastq.gz` — replaces upstream `ch_assembly_fastq = ch_variants_fastq`; the routing no longer overwrites `kraken2/` outputs (see deviations) |
| BOWTIE2_ALIGN | `align_bowtie2` / `align_bowtie2_hostfiltered` | index found by `find -L` on `*.rev.1.bt2[l]`, `--local --very-sensitive-local --seed 1`, unmapped-filtered `samtools view -F4`; `set -euo pipefail`, per-run BAM/log scratch, `samtools quickcheck` + BAM header check + mapped-read reporting (zero mapped is a valid per-sample result; downstream `min_mapped_reads` gates drop it, while tool/BAM errors fail); the `_hostfiltered` branch consumes `kraken2/{sample}.unclassified_{1,2}.fastq.gz` when `kraken2_variants_host_filter=true` (upstream channel routing) |
| IVAR_TRIM | `ivar_trim` | `-m 30 -q 20 -e` (noprimer-gated), optional `-x offset`, log captured; gated amplicon; strict pipefail shell with per-run scratch and output validation |
| BAM_SORT_STATS_SAMTOOLS | `bam_sort_index_trimmed` | merged: `samtools cat` (single input, dropped) → sort → index → stats/flagstat/idxstats; strict shell, per-run scratch, stale clearing and non-empty output validation |
| (align branch) | `bam_sort_index` | same merged trio for the untrimmed BAM, same strict staged/validated shell |
| PICARD_MARKDUPLICATES | `markduplicates` / `markduplicates_wgs` | gated `skip_markduplicates=false`; `--ASSUME_SORTED true --VALIDATION_STRINGENCY LENIENT --TMP_DIR tmp` + `REMOVE_DUPLICATES=true` when `filter_duplicates`; strict shell, per-run scratch, samtools index + stats/flagstat/idxstats validated before publish; upstream replaces `ch_bam` with the marked BAM, the port keeps the pre-dedup BAM in the pipeline and publishes the marked BAM alongside (see deviations) |
| PICARD_COLLECTMULTIPLEMETRICS | `picard_metrics` | `-Xmx4800M` (= 6 GB task × 0.8), LENIENT, `--TMP_DIR tmp`; strict shell, per-run scratch, all 5 metric files validated before publish (aggregate PDF intentionally not declared) |
| MOSDEPTH_AMPLICON | `mosdepth_amplicon` | `--fast-mode --use-median --thresholds 0,1,10,50,100,500 --by collapsed.bed` |
| MOSDEPTH_GENOME | `mosdepth_genome` | `--fast-mode --by 200` |
| PLOT_MOSDEPTH_REGIONS (×2) | `plot_mosdepth_genome` / `plot_mosdepth_amplicon` | glob-gather over production `*.mosdepth.regions.bed.gz` (`{sample}.mosdepth.regions.bed.gz`, R `--input_suffix .mosdepth.regions.bed.gz` so labels are `{sample}`, not `{sample}.mosdepth`) filtered to selected samples passing the `min_mapped_reads` flagstat gate (`sorted.bam.flagstat`; unselected/stale/gate-failed beds dropped, missing evidence is a gate drop); strict set -euo pipefail, Rscript in per-run scratch, per-sample coverage TSV/PDF validated for every bed; the multi-sample heatmap is required only when upstream `plot_mosdepth_regions.r` emits it (5-column named amplicon regions with >1 sample; genome `--by 200` regions are 4-column and yield no heatmap), and no-heatmap shapes / empty upstream channels (all samples filtered by `min_mapped_reads`) emit explicit non-data sentinels (`NO_INPUTS.txt`) only after real R success; R failures propagate |
| FREYJA_VARIANTS | `freyja_variants` | `--ref --variants --depths` |
| FREYJA_DEMIX | `freyja_demix` | `--output --barcodes --meta`, `--depthcutoff` when non-zero; zero-variant guard counts PASS from the real iVar/Freyja column 14 (`PVAL` is column 13) |
| FREYJA_BOOT | `freyja_boot` | `--nt --nb {freyja_repeats} --boxplot pdf`, Freyja 2.0.1 boot files `{sample}.boot_lineages.csv` / `{sample}.boot_summarized.csv` moved to `{sample}.lineages.csv` / `{sample}_summarized.csv` |
| IVAR_VARIANTS | `call_variants_ivar` | `samtools mpileup` (`--ignore-overlaps --count-orphans --no-BAQ --max-depth 0 --min-BQ 0`) \| `ivar variants -t 0.25 -q 20 -m 10 -g -r -p`; strict pipefail shell with per-run scratch; `save_mpileup=true` tees the mpileup stream to `variants/ivar/{sample}.mpileup` via an explicit pipeline branch (off by default — empty placeholder) |
| IVAR_VARIANTS_TO_VCF | `ivar_to_vcf` | `--ignore_strand_bias`, variant-counts log + header-cat MQC tsv; strict fail-closed shell; empty VCF `##contig` derived from the configured FASTA (not hard-coded); local `ivar_variants_to_vcf.py` fixes for inherited PASS/ALT_QUAL/merge-AF bugs (see deviations) |
| BCFTOOLS_SORT | `sort_vcf` | `--output --temp-dir` per-run scratch (default `--output-type z`); strict fail-closed shell; process_medium label (6c/36 GB/8 h) |
| VCF_TABIX_STATS | `sort_vcf` | merged: tabix (`--threads -p vcf -f`) + `bcftools stats` |
| VARIANTS_BCFTOOLS | `call_variants_bcftools` / `call_variants_bcftools_wgs` + `norm_vcf_bcftools` | gated `variant_caller='bcftools'` (amplicon) or `protocol='metagenomic'` (auto, mirroring upstream's derived default — see deviations); mpileup (`--ignore-overlaps --count-orphans --no-BAQ --max-depth 0 --min-BQ 20`) \| `bcftools call` (`--ploidy 1 --multiallelic-caller`) \| reheader \| view `--include 'INFO/DP>=10'`, then `bcftools norm` (`--do-not-normalize --multiallelics -any`) merged with tabix + `bcftools stats` (VCF_TABIX_STATS); strict pipefail shells with per-run scratch and VCF validation; canonical `variants/ivar/` VCF paths shared with the ivar caller — 3.0.0 has no BCFTOOLS_MPILEUP_FILTER process, filtering lives in the BCFTOOLS_FILTER consensus-branch process |
| SNPEFF_ANN | `snpeff_ann` | `-Xmx36g`, `-config/-dataDir` locals, `-csvStats`, summary html move |
| VCF_BGZIP_TABIX_STATS | `snpeff_ann` | merged: bgzip + tabix + `bcftools stats` |
| SNPSIFT_EXTRACTFIELDS | `snpsift_extract` | same ANN[*]/EFF[*] field list, `-s "," -e "."` |
| BCFTOOLS_FILTER | `consensus_filter` / `consensus_filter_bcftools` | ivar-caller branch `--include 'FORMAT/ALT_FREQ >= 0.75'`; bcftools-caller branch `--include 'FORMAT/AD[:1] / FORMAT/DP >= 0.75'` (upstream ext.args, both filtered to the same canonical VCF) |
| TABIX_TABIX | `consensus_filter` | merged |
| IVAR_CONSENSUS (CONSENSUS_IVAR) | `consensus_ivar` / `consensus_ivar_wgs` | gated `consensus_caller='ivar'`; `samtools mpileup --count-orphans --no-BAQ --max-depth 0 --min-BQ 0 -aa` \| `ivar consensus -t 0.75 -q 20 -m 10 -n N`; strict pipefail shell with per-run scratch; writes the canonical `consensus/bcftools/{sample}.consensus.fa` path so downstream consensus-QC rules are shared (see deviations) |
| MAKE_BED_MASK | `consensus_call` | merged: mpileup `-a` + awk low-coverage (<10) positions + `make_bed_mask.py`; strict shell with per-run scratch |
| BEDTOOLS_MERGE | `consensus_call` | merged |
| BEDTOOLS_MASKFASTA | `consensus_call` | merged |
| BCFTOOLS_CONSENSUS | `consensus_call` | `cat fasta \| bcftools consensus` (strict pipefail) |
| RENAME_FASTA_HEADER | `consensus_call` | `sed "s/>/>{sample} /g"` (byte-identical to upstream) |
| QUAST (consensus) | `quast_consensus` | `-r --features --threads`, report.tsv copy; strict shell, stale clearing, per-run scratch, report/header validation (zero consensus inputs emit the explicit empty report); batch run over the whole cohort into one `quast.consensus/` dir — upstream runs one QUAST per sample (`ext.prefix` → per-sample dirs), so MultiQC shows one aggregated sample row here instead of per-sample rows (numeric results equivalent) |
| PANGOLIN_RUN | `pangolin` | `XDG_CACHE_HOME=/tmp/.cache`, `--datadir --outfile --threads` |
| PANGOLIN_UPDATEDATA | `pangolin_updatedata` + `pangolin_run_updated` | gated `pango_database=''`; `pangolin --update-data --datadir reference/pangolin_db` then the same PANGOLIN_RUN shell against the downloaded data |
| NEXTCLADE_RUN | `nextclade` | `--jobs --input-dataset --output-all --output-basename` |
| PLOT_BASE_DENSITY | `plot_base_density` | same script args, `base_qc/` outputs |
| (channel code) | `nextclade_clade_mqc` | upstream builds `nextclade_clade_mqc.tsv` in Nextflow channel code (`getNextcladeFieldMapFromCsv` + `multiqcTsvFromList`); ported as an inline python gather over the per-sample CSVs |
| BCFTOOLS_QUERY | `variants_long_table` / `variants_long_table_bcftools` | `-H -f '%CHROM\t%POS...'` per sample; strict fail-closed shell with per-run `mktemp -d` staging containing only current inputs (legacy fixed staging dirs cleared). The `SAMPLE` placeholder is emitted only after verifying zero data rows across every current query table; Python failures never become placeholders |
| MAKE_VARIANTS_LONG_TABLE | `variants_long_table` / `variants_long_table_bcftools` | merged with query; symlink-collect pattern inside per-run scratch, `--variant_caller {config.variant_caller}`; bcftools-caller query reads the AD field (`[%AD\t]`), ivar query reads REF_DP/ALT_DP; output validated (header + >=2 lines for non-empty tables); `--variant_caller artic_minion` on nanopore |
| FREYJA_UPDATE | `freyja_update` + `freyja_demix_updated` / `freyja_boot_updated` | gated when `freyja_barcodes` or `freyja_lineages` is empty; `freyja update --outdir {config.freyja_db_name}` then the same demix/boot shells against the downloaded DB |
| ADDITIONAL_ANNOTATION | `build_snpeff_db_additional` + `additional_annotation` | gated `additional_annotation` non-empty (off by default upstream); `build_snpeff_db_additional` resolves absolute `-config`/`-dataDir` paths independent of cwd, dispatches `-gff3` (GFF/GFF3) vs `-gtf22` (GTF), fails early on other extensions, stages into a per-run tmp DB and publishes atomically after validating `snpEffectPredictor.bin`; `additional_annotation` uses strict pipefail/per-run scratch and the same fail-closed long-table validation; it adds the upstream `snpeff=5.0` + `snpsift=4.3.1t` pins to `envs/variants_long_table.yaml` because the merged rule invokes both tools |
| PREPARE_PRIMER_FASTA | `prepare_primer_fasta` | `sed -r '/^[ACTGactg]+$/ s/^/X/g'`; with `skip_noninternal_primers=true` copies `reference/primers.fa` through unchanged (upstream `ch_primers` passthrough) |
| CUTADAPT | `cutadapt` | `-Z --cores --overlap 5 --minimum-length 30 --error-rate 0.1`; `-g file: -G file:` default, `-a file: -A file:` when `threeprime_adapters=true`; consumes routed `assembly/reads/`; strict shell + output checks |
| FASTQC (assembly) | `fastqc_primers` | prefix `{sample}.primer_trim` via symlink rename |
| SPADES | `assemble_spades` | `--{config.spades_mode} --memory 72` (upstream `ext.args`; default `rnaviral`), output renames (scaffolds/contigs/gfa gzipped, spades.log) |
| BANDAGE_IMAGE | `bandage` | `--height 1000`, png + svg; upstream GUNZIP_GFA merged in (Bandage 0.9.0 cannot read `.gz` graphs — `gzip -cd` to `{sample}.assembly.gfa` first) |
| BLAST_BLASTN | `blast_assembly` | `-outfmt '6 stitle staxids std slen qlen qcovs'`, DB `find -L *.nin`, header-cat |
| FILTER_BLASTN | `blast_assembly` | merged: awk `$16 > min_contig_length && $18 > min_perc_contig_aligned && $1 !~ /phage/` + header-cat |
| QUAST (assembly) | `quast_assembly` | gunzip of scaffolds in shell, `quast.spades/` dir + tsv symlink; batch run over the whole cohort into one `quast.spades/` dir — upstream runs one QUAST per sample (per-sample `S1.spades/` dirs), so MultiQC shows one aggregated sample row here instead of per-sample rows (numeric results equivalent) |
| ABACAS | `abacas` | `-m -p nucmer`, sorted `.bin`, nucmer delta/filtered/tiling + unused contigs moves |
| UNICYCLER | `assemble_unicycler` | gated on `assemblers` containing `unicycler`; `--threads` in a per-sample scratch dir (unicycler writes generic-named files), `mv assembly.fasta {sample}.scaffolds.fa` + gzip, `assembly.gfa` + log kept; BANDAGE/BLAST/QUAST/ABACAS QC chained as `bandage_unicycler` / `blast_assembly_unicycler` / `quast_assembly_unicycler` / `abacas_unicycler` |
| MINIA | `assemble_minia` | gated on `assemblers` containing `minia`; `-kmer-size 31 -abundance-min 20 -nb-cores {threads} -in input_files.txt`; BLAST/QUAST/ABACAS QC chained as `blast_assembly_minia` / `quast_assembly_minia` / `abacas_minia` (no Bandage: minia has no graph file, upstream runs Bandage only on the unicycler gfa) |
| PLASMIDID | `plasmidid` / `plasmidid_unicycler` / `plasmidid_minia` | gated `skip_plasmidid=false`; one rule per assembler branch, mirroring upstream ASSEMBLY_QC; `--only-reconstruct -C 47 -S 47 -i 60 --no-trim -k 0.80 -d reference/genome.fa` — plasmidID needs no database download (verified: only the reference fasta) |
| KRAKEN2_BUILD | `kraken2_build` | gated `kraken2_db=''`; `kraken2-build --download-taxonomy` + `--download-library {config.kraken2_db_name}` + `--build --threads` into `reference/kraken2_db` (upstream `params.kraken2_db_name`, default `human`) |
| (metagenomic branch) | `mosdepth_genome_wgs` / `picard_metrics_wgs` / `freyja_variants_wgs` / `consensus_call_wgs` / `markduplicates_wgs` / `call_variants_bcftools_wgs` / `consensus_ivar_wgs` | gated `protocol='metagenomic'`; the same shells as their amplicon counterparts running on the untrimmed `sorted.bam`, writing the same canonical outputs (exclusive gates; upstream 3.0.0 protocol enum has no `wgs` value — the port maps the non-amplicon branch to `metagenomic` and calls it `wgs` in rule names) |
| GUNZIP_FASTA/GFF/PRIMER_BED | `gunzip_fasta/gff/primer_bed` | gated on `*_ends_gz`; output to fixed `reference/` paths |
| UNTAR_KRAKEN2_DB | `untar_kraken2_db` | upstream single-top-level-dir strip logic kept + upstream `ext.args2 --no-same-owner` on both tar invocations |
| CUSTOM_GETCHROMSIZES | `prepare_genome` | `samtools faidx` + `cut -f 1,2` |
| COLLAPSE_PRIMERS | `collapse_primers` | `--left_primer_suffix/--right_primer_suffix`; process_medium label (6c/36 GB/8 h) |
| BEDTOOLS_GETFASTA | `get_primer_fasta` | `-s -nameOnly` |
| BOWTIE2_BUILD | `build_bowtie2_index` | `--seed 1 --threads`; process_high label (12c/72 GB/16 h) |
| NEXTCLADE_DATASETGET | `get_nextclade_dataset` | default `nextclade dataset get --name sars-cov-2 --tag 2024-10-17--16-48-48Z --output-dir reference/nextclade_db` (v3pl tag of the MN908947.3 genome config); with `nextclade_dataset` set, copies that local dataset dir into `reference/nextclade_db` instead (offline/staged mode) |
| BLAST_MAKEBLASTDB | `make_blast_db` | `-parse_seqids -dbtype nucl` |
| SNPEFF_BUILD | `build_snpeff_db` | `-Xmx12g`, `-gff3`, genomes/genome symlinks, `snpeff.config` echo |
| MULTIQC | `multiqc` (Illumina) / `multiqc_nanopore` (nanopore) | both passes kept (parse pass + `-e general_stats --ignore *nextclade_clade_mqc.tsv` final pass), strict per-run scratch, `grep -q ">skip_assembly<"` / `>skip_variants<` / `platform=illumina` rm rules, `multiqc_config_illumina.yml`; inputs mirror upstream `ch_multiqc_files` — snpeff `-csvStats` per-sample csv added (SnpEff section), mosdepth fed as genome `global.dist.txt` (distribution plots) + amplicon `all_samples.mosdepth.coverage.tsv` (heatmap), with the genome `summary.txt` additionally kept for the General Stats table (the inert genome coverage.tsv and amplicon per-sample summary.txt are not fed); the runtime-filter reporting half is ported (fail_mapped_reads_mqc.tsv / fail_mapped_samples_mqc.tsv custom content, same headers/rows as upstream `multiqcTsvFromList`, written only when samples fail). Illumina declares report/data + variants + assembly summaries; nanopore (`multiqc_nanopore`) declares report/data + variants summary only, matching the upstream custom CSV script (no nanopore assembly summary) and clears any stale old-port assembly summary |
| multiqc_to_custom_csv.py | `multiqc` / `multiqc_nanopore` | merged; `--platform illumina` → `variants` + `assembly` metrics CSVs; `--platform nanopore` → `variants` metrics CSV only (upstream behavior) |

Ported branches (all gated off by default, mirroring the upstream
`params` defaults; the default run is byte-for-byte the amplicon ivar path):

### Nanopore platform (`platform = "nanopore"`)

The upstream ARTIC chain is ported as gated rules activated with
`--arg platform=nanopore`. Reads are discovered per-barcode from
`config.fastq_dir` (`barcode*/reads.fastq.gz`); the sample→barcode mapping
comes from `config.samples_list` (comma-separated, in samplesheet order —
fixture: `S1,S2` with `barcode1`/`barcode2`), replacing the upstream CSV
samplesheet `barcode` column. `test/fixtures/samplesheet_nanopore.tsv` holds
the fixture mapping and `test/fixtures/raw_nanopore/barcode{1,2}/reads.fastq.gz`
the fixture reads (200 ONT-style SE reads per barcode, clearing
`min_barcode_reads = 100`). `test/run.sh` flips the platform and asserts the
nanopore rule set (TDD branch-flip).

| Upstream process (module) | Port rule | Notes |
| --- | --- | --- |
| BARCODE_QC (with channel code) | `barcode_qc_manifest` | reads `{config.fastq_dir}/barcode*/` like upstream's barcode channel discovery; fail TSVs (no sample / no barcode / under `min_barcode_reads`) written only on failure; the guppyplex yield is enforced post-guppyplex by the `artic_minion` `min_guppyplex_reads` reads_count gate, while `fail_guppyplex_count_samples_mqc.tsv` keeps a placeholder header because guppyplex yields are not pre-known here; envs/coreutils.yaml |
| PYCOQC | `pycoqc` | gated on `sequencing_summary` (upstream `--summary` input); envs/pycoqc.yaml (pycoqc 2.5.2) |
| ARTIC_GUPPYPLEX | `artic_guppyplex` | `--min-length 400 --max-length 700 --max-depth --prefix` (primer_set_version != 1200 window); strict shell/per-run scratch, pigz+gzip test, passes the barcode directory directly to `--directory` (the pattern input is the directory, not a file); envs/artic.yaml (artic 1.6.2 + htslib 1.17, upstream pin) |
| KRAKEN2_NANOPORE | `kraken2_nanopore` + `nanopore_variants_reads_raw` / `_kraken2` | single-end KRAKEN2 shell (`--output /dev/null`, plain unclassified FASTQ compressed with pigz and gzip-tested; strict shell validates report and non-empty FASTQ); variant reads are routed to `fastq/{sample}.variants.fastq.gz` from guppyplex or from Kraken2 unclassified reads per `kraken2_variants_host_filter` |
| NANOPLOT | `nanoplot` | `--N4 --info --dotplot --heatmap`; envs/nanoplot.yaml (1.46.1) |
| ARTIC_MINION | `artic_minion` | consumes routed `fastq/{sample}.variants.fastq.gz` and raw `reference/primers.bed` (upstream input), gated on guppyplex `reads_count > min_guppyplex_reads`; strict shell with per-run scratch and validation before publishing; envs/artic.yaml |
| FILTER_BAM_SAMTOOLS (nanopore) | `filter_bam_samtools_nanopore` | merged: `samtools view -b -F 4` → index → stats/flagstat/idxstats (strict shell, per-run scratch, output validation) |
| MOSDEPTH_GENOME (nanopore) | `mosdepth_genome_nanopore` | `--fast-mode --by 200`; validates and publishes `{sample}.reference.mosdepth.global.dist.txt`, `.summary.txt`, `.per-base.bed.gz`, `.regions.bed.gz` |
| MOSDEPTH_AMPLICON (nanopore) | `mosdepth_amplicon_nanopore` | `--fast-mode --use-median --thresholds 0,1,10,50,100,500 --by collapsed.bed`; validates global/summary/per-base/regions/thresholds outputs |
| PLOT_MOSDEPTH_REGIONS_GENOME / _AMPLICON (nanopore) | `plot_mosdepth_genome_nanopore` / `plot_mosdepth_amplicon_nanopore` | aggregate R plot rules over nanopore regions beds (`{sample}.reference.regions.bed.gz` / `{sample}.amplicon.regions.bed.gz`), gated on `!skip_mosdepth` only (upstream does not gate nanopore mosdepth/plots on `skip_variants`); beds are filtered to selected samples passing `min_guppyplex_reads` (fastq record count) and `min_mapped_reads` (`mapped.sorted.bam.flagstat`), dropping stale/unselected/gate-failed beds; publish `variants/mosdepth/{genome,amplicon}` dirs (per-sample coverage TSV/PDF validated for every bed) and the flat `all_samples_amplicon_coverage_mqc.tsv` heatmap input for MultiQC. Real 4-column genome regions never produce an upstream heatmap (explicit sentinel); 5-column amplicon multi-sample cohorts require the heatmap; empty channels emit `NO_INPUTS.txt` + a header-only MultiQC sentinel |
| FREYJA_VARIANTS (nanopore) | `freyja_variants_nanopore` | same `freyja variants --ref --variants --depths` shell on the primertrimmed BAM (upstream FREYJA_VARIANTS) |
| VCFLIB_VCFUNIQ | `vcfuniq_nanopore` | `vcfuniq` + `bgzip` + `tabix` (upstream vcflib module + merged TABIX_TABIX; strict shell, per-run scratch); envs/vcflib.yaml (1.0.14) — no bcftools steps (the env has vcflib + htslib only) |
| VCF_BGZIP_TABIX_STATS | `bcftools_stats_nanopore` | merged bgzip + tabix + `bcftools stats` on the artic VCF |
| SNPEFF_ANN / SNPSIFT / QUAST / PANGOLIN / NEXTCLADE / FREYJA_BOOT / PLOT_BASE_DENSITY | shared with the Illumina chain | same rules run on the artic consensus/VCF (no duplicates) |
| MULTIQC (nanopore pass) | `multiqc_nanopore` | `scripts/multiqc_config_nanopore.yml` — upstream `assets/multiqc_config_nanopore.yml` ported verbatim minus the kraken module (same exclusion as the illumina config); expand_inputs wires the actual nanopore producer paths (`kraken2/{sample}.report.txt`, `variants/bcftools_stats/{sample}.bcftools.stats.txt`, mosdepth global.dist + `variants/mosdepth/all_samples_amplicon_coverage_mqc.tsv`, 4 barcode-qc fail TSVs, pycoqc.json, nanopore flagstats); outputs report/data + `summary_variants_metrics_mqc.csv` only (upstream custom CSV emits no nanopore assembly summary; stale old-port assembly summary cleared); `rm -rf quast` before the second pass (upstream drops the QUAST section to avoid duplicating the assembly report) |

- `variant_caller='bcftools'` — VARIANTS_BCFTOOLS (`call_variants_bcftools`,
  `norm_vcf_bcftools`), BCFTOOLS_FILTER (`consensus_filter_bcftools`) and the
  bcftools long table (`variants_long_table_bcftools`); activates with
  `--arg variant_caller=bcftools`, deactivating the ivar caller chain
- `skip_fastp=true` — skips `fastp`/`fastqc_trim` only; `fastp_passthrough`
  feeds the raw `cat_fastq` reads to `kraken2`, alignment and assembly
  (upstream `trim_reads = reads`)
- `kraken2_variants_host_filter=true` — routes Kraken2-unclassified reads into
  alignment (`align_bowtie2_hostfiltered` on Illumina) or `artic_minion`
  (`nanopore_variants_reads_kraken2` on nanopore);
  `kraken2_assembly_host_filter=false` routes trimmed reads to
  `assembly_fastq` instead of `assembly_kraken2_reads`
- `threeprime_adapters=true` — cutadapt uses `-a/-A` (3' adapters) instead of
  `-g/-G` (5' primers); `skip_noninternal_primers=true` —
  `prepare_primer_fasta` passes `reference/primers.fa` through unchanged
- `consensus_caller='ivar'` — CONSENSUS_IVAR (`consensus_ivar`) with
  `--arg consensus_caller=ivar`
- non-amplicon (shotgun / "wgs") protocol — `--arg protocol=metagenomic`;
  the untrimmed-BAM counterparts `mosdepth_genome_wgs`, `picard_metrics_wgs`,
  `freyja_variants_wgs`, `consensus_call_wgs`, `markduplicates_wgs`,
  `call_variants_bcftools_wgs`, `consensus_ivar_wgs`; upstream derives
  `variant_caller='bcftools'` for non-amplicon runs (nextflow.config), and the
  port mirrors that derivation in the wgs rules' when conditions — a
  metagenomic run needs no extra `--arg`, the bcftools caller chain
  (`call_variants_bcftools_wgs`, `norm_vcf_bcftools`,
  `consensus_filter_bcftools`, `variants_long_table_bcftools`) runs
  automatically and the iVar caller chain stays amplicon-gated
- alternative assemblers — `--arg assemblers=unicycler` /
  `--arg assemblers=minia` or any comma-separated combination
  (`--arg assemblers=spades,unicycler` runs both in one run, like upstream)
  with their full QC chains (Bandage for spades and unicycler, matching
  upstream; plasmidID per assembler like upstream ASSEMBLY_QC)
- PICARD_MARKDUPLICATES — `--arg skip_markduplicates=false`
- PLASMIDID — `--arg skip_plasmidid=false` (no database download; verified
  upstream uses only the reference fasta)
- network downloads — by default `get_nextclade_dataset` (leave
  `nextclade_dataset` empty); set `nextclade_dataset` to a local dataset
  directory (e.g. `--arg nextclade_dataset=/path/to/dataset`) to copy a
  pre-staged dataset instead (offline/air-gapped hosts). Opt-in downloads:
  `kraken2_build` (leave `kraken2_db` empty), `freyja_update` (leave
  `freyja_barcodes`/`freyja_lineages` empty), `pangolin_updatedata` (leave
  `pango_database` empty)
- ADDITIONAL_ANNOTATION — `--arg additional_annotation=path/to.gff` (also
  accepts `.gff3`, `.gtf`, and their `.gz` forms; `.gtf` builds with `-gtf22`)

Still excluded (see metadata.json): the guppy_basecaller/guppy_barcoder
commercial ONT GPU tools (reads must be basecalled before the workflow;
structural). The upstream runtime channel filters (fastp empty reads,
`min_mapped_reads`, zero-variant samples) are ported as when gates with their
reporting half inside the multiqc rule — see deviations.

### Documented deviations

Everything below has no oxo-flow equivalent and is the closest faithful
approximation; none silently change results:

1. **`config.assemblers` is a comma-separated list in canonical lowercase
   form (commas, no spaces).** The upstream `params.assemblers` accepts any
   comma-separated combination — e.g. `spades,unicycler` runs SPAdes AND
   Unicycler in the same run — trimming and lowercasing each entry. oxo-flow
   `when` conditions have no `in`/contains operator, so the port enumerates
   every combination of the three assemblers with explicit equality tests:
   each assembler family (`assemble_*` plus its Bandage/BLAST/QUAST/ABACAS/
   plasmidID QC chain) is gated on a disjunction of the four combinations
   that contain it. Spelling the list with spaces (`spades, unicycler`) is
   not accepted — upstream's trim is not reproducible without an `in`
   operator. (Negative equality gates were rejected as incorrect:
   `!= 'spades'` would wrongly enable `minia` for
   `assemblers = 'spades,unicycler'`.)
2. **Runtime-filter DROPS are ported per sample through engine `when`
   runtime functions (engine 0.21.2+; `reads_count` and `regex_extract`).**
   The upstream fastp filter (drop samples with 0 reads after trimming,
   wrapped in `if (!params.skip_fastp)`) IS ported: the consumers of the
   selected reads (`kraken2`, `align_bowtie2`, `align_bowtie2_hostfiltered`,
   `assembly_fastq`, `assembly_kraken2_reads`) carry a
   `(config.skip_fastp || reads_count('fastp/{sample}_1.fastp.fastq.gz') > 0)`
   gate, matching upstream's per-sample channel drop with the same
   short-circuit; when `skip_fastp=true`, `fastp_passthrough` stages the raw
   reads at the canonical path so this gate does not skip the downstream
   chain. The `min_mapped_reads` flagstat gate (strict `>` on the mapped count
   parsed out of samtools flagstat text) is ported on the Illumina consumers
   (`ivar_trim`, markduplicates, picard, mosdepth, Freyja, call/consensus,
   `norm_vcf_bcftools`, `snpeff_ann`/`snpsift_extract`,
   Pangolin/Nextclade/base-density), reading `sorted.bam.flagstat` from
   `bam_sort_index` via an explicit dependency or input edge. On nanopore it
   applies only to consumers of the filtered primertrimmed BAM
   (`mosdepth_genome_nanopore`, `mosdepth_amplicon_nanopore`,
   `freyja_variants_nanopore`, Freyja demix/boot) with explicit
   `filter_bam_samtools_nanopore` dependencies; Pangolin/Nextclade/base-density
   consume ARTIC_MINION fasta and are gated only by `min_guppyplex_reads`.
   Flagstat `regex_extract` patterns in `when` encode the literal `(` as
   `\x28`: engine 0.36.1's balanced-paren scanning of grouped
   platform-conditional `when` expressions is quote-unaware, and an escaped
   literal paren in the regex made the Freyja demix/boot
   `((nanopore ...) || (illumina ...))` gates evaluate false; `\x28` matches
   the same character with balanced parentheses. Shell `awk` probes are not
   parsed by the `when` engine and use portable `[(]` instead (never `\x28`,
   which BusyBox awk rejects and GNU gawk treats as an active metacharacter).
   Zero-variant samples are gated by a `regex_extract` over
   `variants/ivar/{sample}.bcftools_stats.txt` on `snpeff_ann`,
   `snpsift_extract`, the consensus rules, Pangolin and Nextclade/base-density
   (platform-conditional because nanopore has no upstream zero-variant
   filter). Long-table rules prune zero-row per-sample queries at runtime and
   emit the header-only `SAMPLE` placeholder only when no data remain
   (`optional = "any"` keeps the rules reachable when a producer is when-gated
   off; each of the three long-table rules also declares the real
   `scripts/make_variants_long_table.py` builder it executes as its last
   input, so oxo-flow 0.38 — which reports an optional-any rule `[skip:
   optional inputs missing]` on a clean tree when its candidates are only
   in-plan producer outputs, oxo-flow issue #1667 — and oxo-flow 0.36.1 at
   execution time keep the rule planned instead of skipping it). The optional
   glob expressions, per-sample selection and shells are unchanged, but the
   always-present builder script permanently satisfies `optional = "any"`:
   when every real candidate glob matches nothing on disk, the two variant
   long-table rules now execute where they were previously skipped and write
   the header-only `SAMPLE\n` placeholder (zero data rows, no fabricated
   rows, reusing the shell's verified zero-input/zero-variant path); missing
   explicit non-glob inputs still fail the rule. iVar still emits a
   placeholder-header VCF for a zero-variant sample (`ivar_to_vcf`), and
   bcftools `norm_vcf_bcftools` still consumes a header-only VCF rather than
   being dropped before norm. Residual ungated aggregate rules:
   `quast_consensus`, `nextclade_clade_mqc`. The reporting half IS ported:
   the multiqc rule regenerates upstream's custom-content TSVs
   (`fail_mapped_reads_mqc.tsv` from the fastp JSONs, `fail_mapped_samples_mqc.tsv`
   from the Bowtie2 flagstats, same headers/rows as `multiqcTsvFromList`),
   written only when samples fail. `min_mapped_reads` config feeds that
   flagstat comparison. Placeholder artifacts (`: > {sample}.scaffolds.fa`
   etc.) stand in where upstream would drop an empty assembly from the
   channel.
3. **MarkDuplicates does not replace `ch_bam`.** Upstream
   `BAM_MARKDUPLICATES_PICARD` swaps `ch_bam` so mosdepth, picard metrics and
   variant calling all consume the marked BAM. The port publishes the marked
   BAM (bam/bai/stats/flagstat/idxstats/metrics) as standalone rules
   (`markduplicates`, `markduplicates_wgs`) while the pipeline keeps the
   pre-dedup BAM — the upstream module itself forbids same-name in/out, and a
   canonical-path swap is impossible in oxo-flow (the rule would read and
   write the same path).
4. **Consensus paths are canonicalised across callers.** Upstream ivar
   consensus publishes under `consensus/ivar/` and bcftools under
   `consensus/bcftools/`. The port's ivar caller writes the canonical
   `variants/ivar/consensus/bcftools/{sample}.consensus.fa` path so
   QUAST/Pangolin/Nextclade/base-density/MultiQC rules are shared across
   both callers with no duplicate outputs.
5. **Kraken2 host-filter routing (both platforms).** Upstream routes
   `ch_variants_fastq` to Kraken2's unclassified reads when
   `kraken2_variants_host_filter=true`, and routes `ch_assembly_fastq` to
   unclassified reads when `kraken2_assembly_host_filter=true` (else to the
   trimmed/raw reads). The port models both channels with distinct canonical
   paths instead of overwriting `kraken2/` outputs: Illumina alignment uses
   `align_bowtie2` or `align_bowtie2_hostfiltered` (the latter consuming
   `kraken2/{sample}.unclassified_{1,2}.fastq.gz`), assembly uses
   `assembly_kraken2_reads` or `assembly_fastq` writing
   `assembly/reads/{sample}_{1,2}.fastq.gz`, and nanopore routes
   `fastq/{sample}.variants.fastq.gz` via `nanopore_variants_reads_raw` or
   `nanopore_variants_reads_kraken2`. **Deviation:** upstream 3.0.0 computes
   `ch_variants_fastq` from Kraken2 unclassified reads on nanopore but then
   passes `ARTIC_GUPPLYPLEX.out.fastq` to `ARTIC_MINION`, leaving
   `--kraken2_variants_host_filter` inert there; the port wires the flag on
   nanopore as its name intends (default `false` keeps upstream behaviour).
6. **`nextclade_clade_mqc.tsv`** is built by inline python instead of Nextflow
   channel code (same input CSVs, same output columns).
7. **`min_contig_length` / `min_perc_contig_aligned`** are used directly in the
   BLAST filter awk expression (upstream interpolates the same params).
8. **Condensed environments.** Rules that merge several upstream processes
   consolidate their conda envs. Exact pins are kept; only conflicts are
   resolved: `sed` 4.8 (cat/fastq, gunzip, untar) vs 4.9 (prepare_primer_fasta,
   filter_blastn, rename_fasta_header) → 4.8 in `coreutils.yaml`, 4.9 in
   `blast.yaml`/`consensus.yaml`; make_bed_mask's samtools 1.14 → 1.22.1 in
   `consensus.yaml`; tabix's htslib 1.21 → 1.22.1 in `bcftools.yaml`;
   r-base 4.2 → 4.2.0 in `r.yaml`; mosdepth's build string
   `=0.3.11=h0ec343a_1` → `=0.3.11` for cross-platform resolution.
   `variants_long_table.yaml` additionally carries upstream `snpeff=5.0` and
   `snpsift=4.3.1t` because the merged `additional_annotation` rule invokes
   both tools (previously the rule's env lacked snpEff/SnpSift and failed with
   exit 127 when the additional-annotation branch was enabled).
9. **QUAST/ABACAS/Bandage inputs** gated by upstream `file(...)` existence
   checks (e.g. empty scaffolds) run unconditionally in the port; on the
   fixture and real data the files always exist.
10. **`save_unaligned` / `save_reference` are not ported as gates.** Upstream
    passes `--un-gz`/`--un-conc-gz` to Bowtie2 when
    `params.save_unaligned=true` (publishing unmapped FASTQs under
    `variants/bowtie2/unmapped/`); the port keeps the key for config parity
    but emits no optional unmapped FASTQ (documented no-op; see the
    config-key lint in `test/test_static_workflow.py`). `save_reference` is likewise a
    publish-only upstream flag; reference files feed every rule and always
    publish. This is unrelated to Kraken2 unclassified reads (controlled by
    the `kraken2_*_host_filter` flags). (`save_ivar_trimmed_bam` does not
    exist at 3.0.0 — only `save_reference`, `save_trimmed_fail`,
    `save_unaligned` and `save_mpileup` do; `save_trimmed_fail` and
    `save_mpileup` are ported as in-rule switches.)
11. **Nanopore barcode discovery is filesystem-based.** Upstream reads the
    `barcode` column of its CSV samplesheet and globs
    `{fastq_dir}/{barcode}*_R1_*.fastq.gz` (+ optional `sequencing_summary`).
    The port discovers `barcode*/` directories from the filesystem like the
    Illumina samples, with the sample→barcode mapping in
    `config.samples_list`; the upstream fail-TSV barcode QC reporting is
    ported as `barcode_qc_manifest`. The ARTIC_MINION optional artic JSON
    report emit is not declared in the multiqc expand_inputs (inert to
    MultiQC — documented deviation).
12. **`scripts/ivar_variants_to_vcf.py` carries local fixes for inherited
    upstream 3.0.0 bugs** (the upstream `dev` branch still has them):
    `PASS` filtering now uses a normalized boolean mask (upstream
    `ivar_df[ivar_df["PASS"] is True]` was always false and crashed with
    `KeyError` under `--pass_only`); a non-numeric/missing `ALT_QUAL` now
    yields the `bq` filter instead of the try/except result being overwritten
    by a `>=` comparison that raised `TypeError`; and the haplotype
    `merge_rule_check` 0.4–0.6 shortcut now tests `0.4 < af < 0.6` (upstream
    `af > 0.4 or af < 0.6` was true for every numeric AF and bypassed the
    distance/consensus logic). Numeric fixtures in `test/test_scripts.py`
    cover both PASS/ALT_QUAL filtering and the merge shortcut.
13. **Nanopore branch correctness fixes beyond upstream 3.0.0 / older port.**
    `artic_guppyplex` passes the pattern input directory directly to
    `--directory` (the engine exposes the barcode directory as `{input[0]}`;
    the old `$(dirname {input[0]})` scanned its parent and silently produced
    no FASTQ) and runs in a per-run scratch dir with strict shell/validation.
    `artic_minion` receives the routed `fastq/{sample}.variants.fastq.gz` and
    the raw `reference/primers.bed` (upstream passes `PREPARE_GENOME.out.primer_bed`,
    not the collapsed mosdepth bed) and is gated on guppyplex
    `reads_count > min_guppyplex_reads` (upstream channel filter); it runs in
    a per-run scratch dir with strict shell and validates all outputs before
    publishing. `kraken2_nanopore` now consumes the `reference/kraken2_db`
    directory produced by `untar_kraken2_db` (the old input
    `kraken2_db/k2_standard` was never produced), compresses the plain
    `--unclassified-out` FASTQ with pigz (the `--gzip-compressed` flag is
    input-only; the previous `.gz` file was plain text), validates a non-empty
    4-line FASTQ + gzip integrity, and no longer uses `|| true`.
    `vcfuniq_nanopore` runs `vcfuniq | bgzip | tabix` as upstream (the port's
    undocumented `bcftools norm/view` steps needed bcftools, which
    `envs/vcflib.yaml` does not pin). Upstream's nanopore `min_mapped_reads`
    filter applies only to consumers of the filtered primertrimmed BAM (and
    QUAST fasta): the port gates `mosdepth_genome_nanopore`,
    `mosdepth_amplicon_nanopore`, `freyja_variants_nanopore` and the four
    Freyja demix/boot rules on the `mapped.sorted.bam.flagstat` and gives
    them explicit `filter_bam_samtools_nanopore` dependencies (also gated on
    `min_guppyplex_reads`). The shared Pangolin/Nextclade/base-density rules
    consume `ARTIC_MINION` fasta and are gated only by `min_guppyplex_reads`
    (with `bam_sort_index` dependencies for their Illumina flagstat branch);
    `quast_consensus` remains a non-per-sample aggregate without the nanopore
    mapped gate (residual documented). The `min_guppyplex_reads` input filter
    is propagated to every nanopore consumer (`artic_minion`,
    `vcfuniq_nanopore`, `filter_bam_samtools_nanopore`,
    `bcftools_stats_nanopore`, `snpeff_ann`/`snpsift_extract`, Pangolin,
    Nextclade, base density, mosdepth and Freyja), so skipped low-read samples
    are dropped consistently upstream. Illumina consumers reading
    `sorted.bam.flagstat` carry explicit `bam_sort_index` dependencies where
    they lack an input edge (`norm_vcf_bcftools`, `snpeff_ann`,
    Pangolin/Nextclade/base density). The nanopore mosdepth rules and both
    nanopore mosdepth plot rules honour `skip_mosdepth` (the plots are not
    `skip_variants`-gated, matching upstream `if (!params.skip_mosdepth)`).
    Nanopore reporting uses a separate `multiqc_nanopore`
    rule declaring only report/data + `summary_variants_metrics_mqc.csv`,
    matching upstream (`multiqc_to_custom_csv.py --platform nanopore` emits no
    de novo assembly summary); any stale old-port
    `summary_assembly_metrics_mqc.csv` is removed. Assembly rules (`assemble_unicycler`,
    `assemble_minia`, their QC chains and plasmidid) now carry the same
    `platform != 'nanopore'` gate as the spades family;
    `call_variants_bcftools*` and `variants_long_table_bcftools` are likewise
    illumina-only.
14. **Fail-closed shells and per-run scratch.** All 104 rule shells begin
    with `set -euo pipefail` (no shell can mask a tool error). Staged rules
    clear stale declared outputs and run scratch in `mktemp -d`
    (EXIT-trapped) before validating outputs and moving them into place.
    This covers the alignment/trimming/variant/consensus/long-table rules as
    well as `bam_sort_index*`, `markduplicates*`, `picard_metrics*`,
    `quast_consensus`, `blast_assembly*`, `plasmidid*`,
    `get_nextclade_dataset`, `mosdepth_*_nanopore`, both plot-mosdepth
    generations, `freyja_demix`/`freyja_boot` (and `_updated`),
    `nextclade` and the MultiQC passes. In `multiqc`, genuinely
    absent optional inputs are skipped explicitly (`[ -e "$f" ] || continue`
    for staged inputs, `[ -f "$flagstat" ] || continue` for the flagstat loop),
    while an `awk`/tool failure fails the rule instead of silently omitting
    `fail_mapped_samples_mqc.tsv`; its awk probe uses portable `[(]`. MultiQC
    staging is per-run: legacy `multiqc_work`/`multiqc_data` and root
    report/summary scratch are cleared at start, current `multiqc_work` and
    custom TSVs live under `mktemp -d` (EXIT-trapped), and MultiQC consumes
    only that run's directory, so stale symlinks/rows cannot leak on rerun or
    sample-subset runs. Long-table placeholders are
    written only after verifying zero data rows across every current
    `bcftools query -H` table; Python/tool failures propagate as rule failures.
    Pattern inputs may arrive as literal glob words (the engine does not
    expand them), but the three long-table shells never glob the shared variant
    directories. They derive exact canonical per-sample paths from the
    engine-injected `config.samples_list` (and filter explicit-path inputs by
    the same allowed sample set), guard `config.skip_pangolin` so stale
    Pangolin tables are never staged, create `variants/ivar`, fail explicit
    non-glob missing paths, count query rows per sample, and prune zero-row
    samples plus their SnpSift/Pangolin annotations. Pre-existing stale
    per-sample files for unselected samples, zero-variant samples or
    `skip_pangolin=true` runs therefore cannot leak into output; stale files
    are left untouched on disk. Empty-sample/zero-data runs emit the
    header-only `SAMPLE` placeholder (`additional_annotation` emits it even
    when only its reference inputs exist, and never retains stale Pangolin
    columns). The engine's plan-time when-aware pruning drops a consumer whose
    hard input producer is when-gated off; all three rules therefore declare
    `optional = "any"` and anchor that optional set with the always-present
    `scripts/make_variants_long_table.py` builder they execute (see
    deviations 2 and 17), keeping them reachable under `skip_pangolin=true`
    and per-sample zero-variant gates. Because the anchor is always present,
    an all-candidates-absent run now executes the shell (instead of being
    skipped as optional inputs missing) and emits the header-only `SAMPLE`
    placeholder with zero data rows. `align_bowtie2*`
    accepts a valid BAM with zero mapped reads as a legitimate per-sample
    result (tool/BAM failures still fail); downstream `min_mapped_reads` gates
    drop the sample. `build_snpeff_db_additional` resolves absolute `-config`/`-dataDir` paths
    from the repo root (fixing the old `$PWD/../reference` path bug after
    `cd .tmp/snpeff_additional`), dispatches `-gtf22` for GTF and `-gff3` for
    GFF/GFF3, rejects other extensions, and stages/publishes the DB
    atomically. `save_mpileup=true` now uses a real pipeline branch (a literal
    `|` stored in a shell variable is not re-parsed as a pipe). The unused
    `from matplotlib import table` import was dropped from
    `make_variants_long_table.py` (pandas-only table script; pinned env still
    carries matplotlib for upstream parity).
15. **The upstream `multiqc_data/versions.yml` and `*_plots` outputs are not
    emitted — at parity, not a deviation.** Verified at the pinned 3.0.0 tag:
    the MULTIQC call receives no versions channel and the config has no
    software_versions dict; MultiQC 1.31's search pattern for the software
    table is `.+_mqc_versions\.(yaml|yml)` (plain `versions.yml` is not
    picked up), and `export_plots` defaults false (flat threshold 2000), so
    upstream emits neither artifact on its default path — matching the port.
16. **G2 scientific-audit corrections (2026-12-20).** Freyja `variants.tsv`
    PASS is column 14 (PVAL is column 13), so all four demix/boot guards now
    filter `$14 == "TRUE"` and were validated against a full 20-column
    iVar/Freyja fixture with both PASS and FAIL rows. Freyja 2.0.1 boot
    `--output_base {sample}.boot` writes `{sample}.boot_lineages.csv` and
    `{sample}.boot_summarized.csv`; both boot rules move those exact names.
    The nanopore mosdepth rules now emit the complete real output set
    (`global.dist`, `summary`, `per-base.bed.gz`, `regions.bed.gz`, and
    `thresholds.bed.gz` for amplicon) with upstream flags; added
    `plot_mosdepth_genome_nanopore` / `plot_mosdepth_amplicon_nanopore` to
    port upstream `PLOT_MOSDEPTH_REGIONS` (per-sample coverage TSV/PDF and
    the flat `all_samples_amplicon_coverage_mqc.tsv` consumed by
    `multiqc_nanopore`), gated on `!skip_mosdepth` only like upstream (not
    `skip_variants`). Both plot generations follow the real upstream R output
    contract: `plot_mosdepth_regions.r` emits a heatmap only when
    `ncol(dat) == 6` (5-column named regions) and there is more than one
    sample, so 4-column genome `--by 200` regions (`chrom start end mean`)
    never produce one while 5-column amplicon regions do; the shells validate
    per-sample coverage TSV/PDF for every input, require the heatmap only for
    the 6-column multi-sample case, and after real R success write explicit
    non-data sentinels for no-heatmap shapes or an empty upstream channel
    (all samples filtered by `min_mapped_reads`, mirroring the empty-channel
    skip). All four plot shells filter the glob to the current
    `config.samples_list` and their producer gates, so stale/unselected/
    gate-failed beds cannot leak on rerun: Illumina checks the
    `sorted.bam.flagstat` `min_mapped_reads` gate and matches the production
    `{sample}.mosdepth.regions.bed.gz` name (extracting `{sample}` and passing
    `--input_suffix .mosdepth.regions.bed.gz` so R labels samples `S1`, not
    `S1.mosdepth`); nanopore checks `mapped.sorted.bam.flagstat`
    `min_mapped_reads` plus the fastq `min_guppyplex_reads` record count.
    Missing evidence is a gate drop, matching the upstream channel semantics.
    Also corrected the nanopore MultiQC input paths
    (`kraken2/{sample}.report.txt`,
    `variants/bcftools_stats/{sample}.bcftools.stats.txt`). All 104 shells
    now use strict mode; rules previously masking failures or retaining stale
    outputs (`bam_sort_index*`, `markduplicates*`, `picard_metrics*`,
    `quast_consensus`, `blast_assembly*`, `plasmidid*`,
    `get_nextclade_dataset`, both plot-mosdepth generations, nanopore
    mosdepth and Freyja) clear stale declared outputs, stage in per-run
    scratch, validate non-empty/header content, and publish atomically.
    `get_nextclade_dataset` replaces the local dataset directory instead of
    mixing old/new files; plasmidID uses `rm -rf` + atomic rename so reruns
    cannot nest results. Environment specs use explicit channel-qualified
    direct pins (no pip); a committed transitive lockfile is not included —
    conda resolves the full closure at env-creation time, which is a
    documented boundary rather than a claim of lockfile reproducibility.
    CI pins the oxo-flow v0.36.1 release asset with its SHA-256 checksum
    instead of `releases/latest`.

17. **Engine preflight parity notes (documented; unchanged from upstream 3.0.0).**
    `kraken2` runs with Kraken2's default `--confidence 0.0`. At
    nf-core/viralrecon 3.0.0 (commit `395079f1`), the Kraken2 module
    (`modules/nf-core/kraken2/kraken2/main.nf`) applies only `$args`
    (`def args = task.ext.args ?: ''`) and passes no `--confidence`;
    `conf/modules_illumina.config:122-123` sets `KRAKEN2_KRAKEN2`
    `ext.args = '--report-zero-counts'`, and `conf/modules.config` itself only
    defines FASTQC/MULTIQC and includes the platform config (lines 42-46).
    Host-read classification can therefore assign related-species/contaminant
    k-mers; no confidence override is exposed, matching upstream defaults.
    `align_bowtie2` / `align_bowtie2_hostfiltered` emit Bowtie2 alignments
    without `--rg-id`, matching upstream `conf/modules_illumina.config:149-151`
    (`BOWTIE2_ALIGN` `ext.args = '--local --very-sensitive-local --seed 1'`,
    `ext.args2 = '-F4 -bhS'`, applied as `$args`/`$args2` in
    `modules/nf-core/bowtie2/align/main.nf`); read groups are not required by
    the iVar/bcftools consensus chain; this port exposes no config knob for RG
    flags, so downstream BAM consumers that need `@RG` metadata require
    editing both align shells to add `--rg-id {sample}` (or equivalent RG
    flags). These appear as informational `SCI-KRAKEN2-CONFIDENCE` /
    `SCI-BOWTIE2-NO-RG` engine preflight notes (not errors). Long-table rules
    carry the static builder-script anchor described in deviations 2 and 14 so
    engine 0.38 clean-tree plans schedule them (`optional inputs missing`
    skips are asserted absent across the whole `test/check_plans.sh` matrix).
    Because that script input is always present, `optional = "any"` is
    permanently satisfied: when every real candidate glob is absent at
    execution time, `variants_long_table` / `variants_long_table_bcftools`
    now run where engine 0.38 plan-skipped them and 0.36.1 execution-skipped
    them, and the shell emits the header-only `SAMPLE\n` placeholder (zero
    data rows, no fabricated rows), consistent with its verified
    zero-input/zero-variant path; missing explicit non-glob inputs still fail
    closed.

### Resources

Resource labels map 1:1 to upstream `withLabel` profiles: `process_single`
(1c/6 GB/4 h), `process_low` (2c/12 GB/4 h), `process_medium`
(6c/36 GB/8 h), `process_high` (12c/72 GB/16 h). Fastp/SPAdes memory and
`-Xmx` JVM sizes are derived from the same values as upstream.

## Test

```bash
bash test/run.sh
```

Requires Python 3.11+ with `pandas`, `numpy`, `scipy` and `biopython` for the
executed script/rule tests (CI installs them into a venv; set `PYTHON=...` to
select an interpreter, e.g. the pinned `ivar_vcf` env on the bench host). The
engine tests use `oxo-flow` on `PATH` or the binary named by `OXO`.

The suite has five layers, all run by `test/run.sh`:

1. **Engine-level (oxo-flow validate/lint/dry-run/debug)** — default plan and
   a branch matrix (`skip_fastp=true`, `kraken2_variants_host_filter=true`,
   both `kraken2_assembly_host_filter` values, `skip_kraken2=true`,
   `threeprime_adapters=true`, `skip_noninternal_primers=true`,
   `additional_annotation`, `skip_pangolin=true`, Freyja default/updated/
   `skip_freyja`/`skip_freyja_boot` (Illumina and nanopore), nanopore
   default/host-filter/skip-kraken2 and nanopore +
   `assemblers=unicycler|minia`) asserting the expected `[run:]` rules and
   `debug`-expanded inputs/paths. These execute the real engine and plan
   logic; they do not run the tools.
2. **Executed shell tests** (`test/test_rule_*.py`: annotation, consensus,
   nanopore, routing, snpeff, variants; plus `test/test_harness.py`,
   `test/test_audit_g2.py`, `test/test_audit_g2_strict.py`,
   `test/test_audit_g2_multiqc.py`) — extract
   the real rule shells from `main.oxoflow`, substitute engine placeholders in
   an isolated temp workdir (including literal unexpanded glob inputs,
   matching the engine; `test_harness.py` asserts the harness never expands
   them in Python so reverting that fidelity fails the suite), stub only the
   external binaries that the test is not exercising, and execute the shells
   under bash. Covers real outputs/exit codes, rerun/stale-output cleanup,
   failure injection (tool exits non-zero, partial Python output,
   missing/empty outputs, malformed VCF/FASTQ), numeric long-table AF
   assertions, zero-variant/mixed-cohort/`skip_pangolin=true` input handling,
   stale per-sample files seeded in the actual variant/Pangolin directories
   (sample subset, skip_pangolin, mixed, zero), `save_mpileup` tee,
   `threeprime_adapters` flag selection, `skip_noninternal_primers`
   passthrough, GFF3/GTF dispatch, reference-derived empty-VCF contigs,
   nanopore kraken2 gzip output, the production multiqc shells (Illumina and
   fresh-workdir nanopore declared-outputs only, missing optional flagstat
   skip, real awk failure, low-mapped/zero-fastp custom TSVs, rerun/sample-
   subset stale-scratch isolation, second-pass flags, and gawk when
   available), nanopore route/minion shells, Freyja PASS-column-14 and real
   boot filenames (with mutation tests reverting each to the old behavior),
   nanopore mosdepth output flags/validation, plot-mosdepth 4-column genome
   vs 5-column amplicon output contracts (faithful R stub; heatmap only when
   upstream emits it; per-sample validation; all-samples-filtered zero-input
   sentinels; production `{sample}.mosdepth.regions.bed.gz` naming/suffix
   mutation tests; Illumina and nanopore stale/unselected/gate-failed bed
   filtering) plus optional real-Rscript contract and production-named shell
   tests of `scripts/plot_mosdepth_regions.r` when R and its packages are
   installed, nextclade replacement, and strict staging/rerun/failure tests
   for BAM/Picard/QUAST/BLAST/plasmidID (with a plasmidID nesting mutation).
   These are executed for the logic branches (including default-off branches)
   with boundary stubs.
3. **Executed script tests** (`test/test_scripts.py`) — numeric fixtures for
   `ivar_variants_to_vcf.py` (PASS-only mask, ALT_QUAL `bq` threshold and
   non-numeric handling, merge-AF interval/distance cases) and
   `make_variants_long_table.py` (AF rounding and AD/ivar query parsing).
4. **Real-engine minimal execution tests** (`test/check_engine_runs.py`,
   helpers in `test/engine_minimal.py`) — extract selected production rule
   blocks from `main.oxoflow` into minimal env-less workflows and run them
   through the real oxo-flow scheduler with boundary stubs on `PATH`. Exercises
   literal-glob input substitution and runtime `when` gates for zero-variant,
   mixed-cohort, `skip_pangolin=true` and sample-subset long-table/
   additional-annotation runs for all three rules, seeding stale per-sample
   files in the actual variant/Pangolin directories; real Freyja
   demix/boot (both platforms, updated branch, low-mapped/low-read and
   skip-flag false gates) with a boundary `freyja` stub that emits real
   full-schema files; a parallel `-j 4`
   flagstat dependency race with a deliberately slow producer;
   `min_guppyplex_reads` propagation across all six downstream nanopore rules
   (plus a `reads_count` strict-`>` control); nanopore mosdepth
   genome/amplicon flag/output and 4-column genome / 5-column amplicon plot
   scenarios (production `{sample}.mosdepth.regions.bed.gz` Illumina beds
   asserting Rscript ran + real rows published, 4-column/5-column nanopore
   output contracts, selected-sample and min_mapped/min_guppyplex gate
   filtering, `!skip_mosdepth`-only gating and Rscript failure); all-samples-
   filtered `min_mapped_reads` scenarios with stale production beds proving
   both Illumina plot rules and both nanopore plot rules drop stale beds,
   never invoke Rscript and emit sentinels instead of failing; and
   `align_bowtie2` accepting valid zero-mapped BAMs while a real tool failure
   still fails and downstream gates skip.
5. **Static and policy checks** (`test/test_static_workflow.py`,
   `test/test_env_audit.py`) — README/doc assertions,
   per-run scratch pattern, gzip `-f`, strict shells for every rule,
   no masked placeholders/`|| true`, new-rule gates and explicit dependency
   edges, a config-key lint allowlisting only the documented `save_unaligned`
   no-op, exact channel-qualified env pins with no `pip`, all env specs
   referenced/used, and the pinned CI engine asset/checksum.

## License

This workflow is Apache-2.0 (see [LICENSE](LICENSE) and
[NOTICE](NOTICE.md)). It is a port of nf-core/viralrecon, which is MIT
licensed — the upstream license is preserved verbatim at
[LICENSE.upstream](LICENSE.upstream).
