# oxo-flow-viralrecon — Viral assembly and intrahost variant calling for Illumina and Oxford Nanopore amplicon data

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Official port of [`nf-core/viralrecon`](https://github.com/nf-core/viralrecon) @ `3.0.0` — same tool versions and equivalent analysis steps, invoked through oxo-flow. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

[![CI](https://github.com/oxo-flow-community/oxo-flow-viralrecon/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-viralrecon/actions/workflows/ci.yml)

This workflow turns paired-end Illumina amplicon reads (or Oxford Nanopore
barcode reads) into a complete viral genomics report: read QC and trimming
(FastQC, fastp), host-sequence removal (Kraken2), alignment to a user-provided
reference genome (Bowtie2), primer trimming (iVar), intrahost variant calling
and annotation (iVar or bcftools, snpEff/SnpSift), consensus building with
low-coverage masking (bcftools or ivar), lineage assignment and deconvolution
(Pangolin, Nextclade, Freyja), de novo assembly with QC (Cutadapt → SPAdes /
Unicycler / minia → Bandage / BLAST / QUAST / ABACAS / plasmidID — any
comma-separated combination), and a single MultiQC report.

The repository ships a tiny end-to-end fixture (2 samples, 1000 read pairs
each, a 6 kb SARS-CoV-2-like reference, and stub Kraken2/Pangolin/Freyja
databases) so the workflow can be exercised without fetching reference data.
The only network step on the default path is the Nextclade dataset download;
`config.nextclade_dataset` can point at a local copy (see Requirements).
Supported `platform` values are `illumina` (default) and `nanopore`; supported
`protocol` values are `amplicon` (default) and `metagenomic`.

## Installation

### 1. Install oxo-flow

This workflow requires **oxo-flow >= 0.21.2**: the per-sample runtime gates
use `reads_count` and `regex_extract` inside `when` conditions (older engines
do not evaluate those filters and would run/skip the wrong samples). Validated
and CI-pinned on **v0.36.1**. Release binary (recommended):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
```

Alternatively via conda: `conda install -c bioconda oxo-flow-cli` (note the
conda package may lag behind releases; other platform binaries are on the
[releases page](https://github.com/Traitome/oxo-flow/releases)).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-viralrecon.git
cd oxo-flow-viralrecon
```

### 3. Requirements

**(a) Reference data** — the workflow takes every reference as a local file;
the files shipped in `reference/` and `test/fixtures/` are test fixtures, so
replace them with real data before running:

- reference genome FASTA (`config.fasta`, default `reference/genome.fa`) and
  annotation GFF/GTF (`config.gff`, default `reference/genome.gff`) —
  uncompressed, or set `fasta_ends_gz` / `gff_ends_gz` to `true` to run the
  gunzip steps first
- primer scheme BED (`config.primer_bed`, default `reference/primers.bed`) for
  the amplicon protocol
- Kraken2 host-removal database as a tar.gz (`config.kraken2_db`, default
  `reference/kraken2_db.tar.gz`; the fixture is a stub — use a real database
  for real data)
- Pangolin data directory (`config.pango_database`) and Freyja barcodes /
  lineages files (`config.freyja_barcodes` / `config.freyja_lineages`; the
  fixture paths are placeholders for real runs)
- Nextclade dataset: downloaded automatically (`nextclade dataset get --name
  sars-cov-2 --tag 2024-10-17--16-48-48Z`) when `config.nextclade_dataset` is
  empty (the default). Set `config.nextclade_dataset` (or pass `--arg
  nextclade_dataset=/path/to/dataset`) to a pre-staged local dataset directory
  to copy it into `reference/nextclade_db` instead and skip the download; this
  is required on offline/air-gapped hosts.
- paired-end Illumina FASTQs at `<raw_dir>/<sample>_R1.fastq.gz` and
  `<raw_dir>/<sample>_R2.fastq.gz` (`config.raw_dir`), or — with
  `platform = "nanopore"` — ONT reads as `<fastq_dir>/<barcode>XX/reads.fastq.gz`
  (`config.fastq_dir`) with sample→barcode mappings in the metadata table
  (see "Run on your own data")

**(b) Compute** — resource labels map 1:1 to the upstream `withLabel` profiles
(`process_single` 1c/6 GB, `process_low` 2c/12 GB, `process_medium` 6c/36 GB,
`process_high` 12c/72 GB); the heaviest rules need up to **12 CPUs / 72 GB per
rule**. The oxo-flow resource pool queues work rather than oversubscribing.

**(c) Tool delivery / environments** — conda environments with pinned versions
(`envs/*.yaml`, conda-forge + bioconda channels, exact channel-qualified pins
mirroring the upstream module environment files). **Conda or mamba is
required**; no containers are used. `oxo-flow run` creates each
content-addressed conda environment (`<name>-<hash8>`, hash of the YAML
content) on first use and reuses it; no manual activation is required. Inspect
or check them with `oxo-flow env list main.oxoflow` and `oxo-flow env check
main.oxoflow` (`env check` verifies backend/spec readiness and does not build
environments). For pre-staged/offline hosts, create the exact runtime envs
ahead of time with `conda env create -n <yaml-name>-<sha256(envs/<spec>)[:8]>
-f envs/<spec>`.

## Usage

```bash
# Validate, lint, inspect environments and preview the fixture plan
oxo-flow validate main.oxoflow
oxo-flow lint main.oxoflow
oxo-flow env check main.oxoflow
oxo-flow dry-run main.oxoflow --samples first:1

# Run the shipped fixture end to end (2 samples)
oxo-flow run main.oxoflow --samples first:1

# Full acceptance suite (engine checks + offline executed tests; backs up and
# restores any pre-existing results/, .oxo-flow/ and logs/)
bash test/run.sh
```

> **Network and fixture defaults.** The default run executes
> `get_nextclade_dataset` (`nextclade dataset get`), so it needs network access
> unless you pass `--arg nextclade_dataset=/path/to/local_dataset` for
> offline/air-gapped runs. The default `kraken2_db` and `pango_database`
> (and Freyja barcode/lineage) paths point at bundled fixture stubs/placeholders;
> replace them with real databases for real data.

### Run on your own data

**Illumina paired-end cohort.** Put reads at
`<raw_dir>/<sample>_R1.fastq.gz` and `<raw_dir>/<sample>_R2.fastq.gz` where
`<sample>` is the sample id. The default `[[sample_groups]]` contains the
fixture samples `S1` and `S2`; declare your own cohort with `--samples
@samples.tsv` (TSV with `name` and comma-separated `samples`), `--samples
P1,P2`, or edit `[[sample_groups]]` in `main.oxoflow`:

```tsv
name	samples
cohort	P1,P2
```

```bash
oxo-flow dry-run main.oxoflow --samples @samples.tsv \
    --arg raw_dir=/data/project/reads \
    --arg fasta=/data/ref/genome.fa \
    --arg gff=/data/ref/genome.gff \
    --arg primer_bed=/data/ref/primers.bed \
    --arg kraken2_db=/data/kraken2_db.tar.gz \
    --arg pango_database=/data/pangolin_db \
    --arg freyja_barcodes=/data/freyja_barcodes.csv \
    --arg freyja_lineages=/data/freyja_lineages.json \
    --arg nextclade_dataset=/data/nextclade_dataset
# Replace dry-run with run -j 8 (put flags before --samples/--arg):
oxo-flow run -j 8 main.oxoflow --samples @samples.tsv \
    --arg raw_dir=/data/project/reads \
    --arg fasta=/data/ref/genome.fa \
    --arg gff=/data/ref/genome.gff \
    --arg primer_bed=/data/ref/primers.bed \
    --arg kraken2_db=/data/kraken2_db.tar.gz \
    --arg pango_database=/data/pangolin_db \
    --arg freyja_barcodes=/data/freyja_barcodes.csv \
    --arg freyja_lineages=/data/freyja_lineages.json \
    --arg nextclade_dataset=/data/nextclade_dataset
```

The examples keep the default `out_dir` (`results/`); pass `--arg out_dir=<dir>`
to relocate the outputs of only the 5 rules that honor it (`fastqc_raw`,
`fastqc_trim`, `fastqc_primers`, `multiqc`, `multiqc_nanopore`). The other 99
rules ignore `out_dir`: 98 declare workflow-relative outputs under the engine
workdir (`fastp/`, `kraken2/`, `variants/`, `assembly/`, `reference/`,
`fastq/`, `qc/`, `pycoqc/`, `nanoplot/`), and `freyja_update` writes under
`freyja_db_name` (default `reference/freyja_db`).

Notes:

- For gzip-compressed references add `--arg fasta_ends_gz=true` (and/or
  `gff_ends_gz=true`, `primer_bed_ends_gz=true`); the gunzip steps write the
  canonical `reference/genome.fa`, `reference/genome.gff` and
  `reference/primers.bed` paths consumed downstream.
- Leaving `kraken2_db` empty enables the opt-in `kraken2_build` download;
  leaving `freyja_barcodes`/`freyja_lineages` empty enables `freyja_update`;
  leaving `pango_database` empty enables `pangolin_updatedata`.
- `protocol = "metagenomic"` (shotgun) automatically uses the bcftools
  variant-caller chain; add `--arg consensus_caller=ivar` for the iVar
  consensus branch, `--arg skip_markduplicates=false` for MarkDuplicates, and
  `--arg skip_plasmidid=false` for plasmidID. Alternative assemblers accept
  any comma-separated combination in canonical lowercase order without spaces:
  `--arg assemblers=spades,unicycler` runs both in one run.
- `--arg additional_annotation=/data/extra.gff` adds an extra GFF/GFF3/GTF
  (`.gz` accepted; `.gtf` is built with `-gtf22`).

**Nanopore cohort.** Set `platform = "nanopore"` and point `fastq_dir` at a
directory containing one subdirectory per barcode (e.g. `barcode1/reads.fastq.gz`).
The sample set comes from `[[sample_groups]]` / `--samples` and is exposed to
rules as engine-injected `config.samples_list`; each sample must have a
sample→barcode row in the metadata TSV:

```tsv
sample	barcode
P1	barcode1
P2	barcode2
```

Because `[workflow] metadata_file` feeds `{meta.barcode}` while shells read
the mirrored `[config] metadata_file`, update **both** keys in `main.oxoflow`
to your TSV (e.g. `/data/ont/barcodes.tsv`), or edit the file they point to.
Then run:

```bash
oxo-flow dry-run main.oxoflow --samples @samples.tsv --arg platform=nanopore \
    --arg fastq_dir=/data/ont --arg fasta=/data/ref/genome.fa \
    --arg gff=/data/ref/genome.gff --arg primer_bed=/data/ref/primers.bed \
    --arg kraken2_db=/data/kraken2_db.tar.gz \
    --arg pango_database=/data/pangolin_db \
    --arg freyja_barcodes=/data/freyja_barcodes.csv \
    --arg freyja_lineages=/data/freyja_lineages.json \
    --arg nextclade_dataset=/data/nextclade_dataset
oxo-flow run -j 8 main.oxoflow --samples @samples.tsv \
    --arg platform=nanopore --arg fastq_dir=/data/ont \
    --arg fasta=/data/ref/genome.fa --arg gff=/data/ref/genome.gff \
    --arg primer_bed=/data/ref/primers.bed \
    --arg kraken2_db=/data/kraken2_db.tar.gz \
    --arg pango_database=/data/pangolin_db \
    --arg freyja_barcodes=/data/freyja_barcodes.csv \
    --arg freyja_lineages=/data/freyja_lineages.json \
    --arg nextclade_dataset=/data/nextclade_dataset
```

Pangolin and Freyja are active on the nanopore branch, so the
`pango_database`, `freyja_barcodes` and `freyja_lineages` overrides above must
point at real databases for real data (leave them empty to enable the opt-in
download rules instead of using fixture placeholders).

ONT reads must be basecalled before the workflow (commercial
`guppy_basecaller`/`guppy_barcoder` are not ported). Optional
`sequencing_summary` enables PycoQC; `primer_set_version` selects the
guppyplex read-length window (1200 → 250-1500 bp, otherwise 400-700 bp).

## Configuration

#### `[workflow]` keys

| key | default | meaning |
|---|---|---|
| `metadata_file` | `test/fixtures/samplesheet_nanopore.tsv` | Sample→barcode TSV (`sample<TAB>barcode`) used by `{meta.barcode}` for nanopore rules; must be kept in sync with the mirrored `[config] metadata_file` below |
| `sample_groups` | `[[sample_groups]] name="cohort"; samples=["S1","S2"]` | Default fixture cohort; override samples with `--samples @samples.tsv` or edit the list |

#### `[config]` keys

All 76 `[config]` keys are listed below with defaults and units/allowed
values. `config.metadata_file` mirrors `[workflow] metadata_file` so shell
commands can reference `{config.metadata_file}`; keep both in sync.

#### Input reads, cohort, platform and outputs

| key | default | allowed / units / notes |
|---|---|---|
| `raw_dir` | "test/fixtures/raw" | directory; paired-end Illumina reads `<raw_dir>/<sample>_R1.fastq.gz` / `_R2.fastq.gz` |
| `out_dir` | "results" | directory; output prefix for only the 5 rules that honor it (`fastqc_raw`, `fastqc_trim`, `fastqc_primers`, `multiqc`, `multiqc_nanopore`). The other 99 rules ignore it: 98 declare workflow-relative outputs under the engine workdir (`fastp/`, `kraken2/`, `variants/`, `assembly/`, `reference/`, ...) and `freyja_update` writes under `freyja_db_name` (default `reference/freyja_db`) |
| `platform` | "illumina" | `illumina` (default) or `nanopore` |
| `protocol` | "amplicon" | `amplicon` (default) or `metagenomic` (shotgun; derives `variant_caller=bcftools` automatically) |
| `fastq_dir` | "test/fixtures/raw_nanopore" | directory; nanopore input root containing `<barcode>/reads.fastq.gz` (e.g. `barcode1/reads.fastq.gz`) |
| `sequencing_summary` | (empty) | path; optional ONT `sequencing_summary.txt` (enables PycoQC) |
| `metadata_file` | "test/fixtures/samplesheet_nanopore.tsv" | path; sample-to-barcode TSV (`sample<TAB>barcode`) for nanopore; mirrored from `[workflow] metadata_file` so shells can read it — update BOTH when changing the mapping |
| `multiqc_title` | (empty) | string; passed to MultiQC `--title` when non-empty |
| `primer_set_version` | 400 | int; ARTIC primer-set version; 1200 -> guppyplex 250-1500 bp, otherwise 400-700 bp |
| `min_barcode_reads` | 100 | int; minimum reads per barcode directory (barcode-QC manifest failure threshold) |
| `min_guppyplex_reads` | 10 | int; strict `>` gate on guppyplex reads (artic_minion and downstream nanopore consumers) |
| `skip_pycoqc` | false | bool; skip PycoQC (nanopore) |
| `skip_nanoplot` | false | bool; skip NanoPlot (nanopore) |
| `artic_minion_model` | (empty) | string; artic minion `--model` (empty = default model) |
| `artic_minion_model_dir` | (empty) | path; artic minion `--model-dir` (empty = `$(which artic)/models`) |

#### Reference files, databases and network

| key | default | allowed / units / notes |
|---|---|---|
| `fasta` | "reference/genome.fa" | path; reference genome FASTA (uncompressed unless `fasta_ends_gz=true`) |
| `gff` | "reference/genome.gff" | path; annotation GFF/GTF (uncompressed unless `gff_ends_gz=true`) |
| `primer_bed` | "reference/primers.bed" | path; amplicon primer-scheme BED (uncompressed unless `primer_bed_ends_gz=true`) |
| `fasta_ends_gz` | false | bool; gunzip the FASTA first (output at `reference/genome.fa`) |
| `gff_ends_gz` | false | bool; gunzip the GFF first (output at `reference/genome.gff`) |
| `primer_bed_ends_gz` | false | bool; gunzip the primer BED first (output at `reference/primers.bed`) |
| `kraken2_db` | "reference/kraken2_db.tar.gz" | path; Kraken2 database tar.gz used for host removal; empty leaves the DB to the opt-in `kraken2_build` download |
| `kraken2_db_name` | "human" | string; library name downloaded by `kraken2_build` when `kraken2_db` is empty (`human`) |
| `nextclade_dataset` | (empty) | path; pre-staged local Nextclade dataset directory copied into `reference/nextclade_db` (offline/air-gapped); empty downloads the pinned dataset (`nextclade dataset get`) |
| `nextclade_dataset_name` | "sars-cov-2" | string; Nextclade dataset name (`sars-cov-2`) |
| `nextclade_dataset_tag` | "2024-10-17--16-48-48Z" | string; Nextclade dataset tag (`2024-10-17--16-48-48Z`) |
| `pango_database` | "test/fixtures/refs/pangolin_db" | path; Pangolin data directory; empty enables the opt-in `pangolin_updatedata` download |
| `freyja_barcodes` | "test/fixtures/refs/freyja_barcodes.csv" | path; Freyja barcode CSV; empty enables the opt-in `freyja_update` download |
| `freyja_db_name` | "reference/freyja_db" | path; output directory for `freyja_update` downloads (`reference/freyja_db`) |
| `freyja_lineages` | "test/fixtures/refs/freyja_lineages.json" | path; Freyja curated lineages JSON (must be JSON; CSV not accepted by `freyja boot`) |
| `freyja_repeats` | 100 | int; Freyja bootstrap repeats |
| `freyja_depthcutoff` | 0 | int; Freyja depth cutoff (0 = default) |
| `additional_annotation` | (empty) | path; optional extra GFF/GFF3/GTF (or `.gz`) added to the snpEff database; `.gtf` is built with `-gtf22` |

#### Variant calling, consensus and reporting

| key | default | allowed / units / notes |
|---|---|---|
| `variant_caller` | "ivar" | `ivar` (default for amplicon) or `bcftools`; metagenomic protocol always derives `bcftools` |
| `consensus_caller` | "bcftools" | `bcftools` (default) or `ivar` |
| `min_mapped_reads` | 1000 | int; strict `>` gate on mapped reads (flagstat) for downstream Illumina consumers and nanopore BAM consumers; also drives the MultiQC fail-mapped table |
| `kraken2_variants_host_filter` | false | bool; true routes Kraken2-unclassified reads to variant calling (`align_bowtie2_hostfiltered` on Illumina, `nanopore_variants_reads_kraken2` on nanopore) |
| `kraken2_assembly_host_filter` | true | bool; true (default) routes Kraken2-unclassified reads to assembly (`assembly_kraken2_reads`); false uses `assembly_fastq` |
| `ivar_trim_noprimer` | false | bool; iVar `trim -e` (no primer-pair checking) |
| `ivar_trim_offset` | (empty) | int; optional iVar `-x` primer offset (empty = unset) |
| `save_mpileup` | false | bool; keep mpileup output (tee) |
| `save_unaligned` | false | bool; upstream publish-only flag; not ported as gates (documented no-op) |
| `save_trimmed_fail` | false | bool; keep fastp failed-read outputs |
| `filter_duplicates` | false | bool; enable duplicate filtering on the variant caller output |
| `skip_variants` | false | bool; skip variant calling |
| `skip_picard_metrics` | false | bool |
| `skip_markduplicates` | true | bool; default true |
| `skip_mosdepth` | false | bool |
| `skip_ivar_trim` | false | bool |
| `skip_freyja` | false | bool |
| `skip_freyja_boot` | false | bool |
| `skip_consensus` | false | bool |
| `skip_variants_quast` | false | bool |
| `skip_pangolin` | false | bool |
| `skip_nextclade` | false | bool |
| `skip_snpeff` | false | bool |
| `skip_variants_long_table` | false | bool |
| `skip_consensus_plots` | false | bool |

#### De novo assembly and downstream QC

| key | default | allowed / units / notes |
|---|---|---|
| `assemblers` | "spades" | comma-separated canonical lowercase subset of `spades`, `unicycler`, `minia` (no spaces; e.g. `spades,unicycler`) |
| `spades_mode` | "rnaviral" | `rnaviral` (default) or `corona` / `metaviral` as supported by SPAdes |
| `min_contig_length` | 200 | int; minimum assembly contig length |
| `min_perc_contig_aligned` | 0.7 | float 0-1; minimum percentage of a contig aligned to the reference |
| `primer_left_suffix` | "_LEFT" | string; primer name suffix for left primers (`_LEFT`) |
| `primer_right_suffix` | "_RIGHT" | string; primer name suffix for right primers (`_RIGHT`) |
| `threeprime_adapters` | false | bool; cutadapt `-a/-A` (3' adapters) instead of `-g/-G` (5' primers) |
| `skip_noninternal_primers` | false | bool; pass `reference/primers.fa` through unchanged in `prepare_primer_fasta` |
| `skip_assembly` | false | bool |
| `skip_assembly_quast` | false | bool |
| `skip_abacas` | false | bool |
| `skip_bandage` | false | bool |
| `skip_blast` | false | bool |
| `skip_cutadapt` | false | bool |
| `skip_plasmidid` | true | bool; default true |

#### Step skips (read processing)

| key | default | allowed / units / notes |
|---|---|---|
| `skip_fastqc` | false | bool |
| `skip_fastp` | false | bool; when true, `fastp_passthrough` stages raw reads at the canonical trimmed paths and fastp/fastqc_trim are skipped |
| `skip_kraken2` | false | bool; skip Kraken2 host removal (assembly/alignment use trimmed reads) |

## Outputs and QC

Where outputs land depends on the rule. Only 5 of the 104 rules honor
`out_dir` (default `results/`): `fastqc_raw`, `fastqc_trim`,
`fastqc_primers`, `multiqc` and `multiqc_nanopore`. The other 99 rules do not:
98 declare workflow-relative outputs under the engine workdir (`fastp/`,
`fastq/`, `kraken2/`, `variants/`, `assembly/`, `reference/`, `qc/`,
`pycoqc/`, `nanoplot/`), and `freyja_update` writes under `freyja_db_name`
(default `reference/freyja_db`). This mirrors the upstream publishDir layout,
but `--arg out_dir=<dir>` only relocates the FastQC and MultiQC outputs; the
workdir-relative paths below are unaffected.

Under `out_dir` (default `results/`):

```
results/                                  (or your out_dir value)
├── fastqc/{raw,trim}/                    FastQC reports (raw + trimmed)
├── assembly/cutadapt/fastqc/             FastQC reports of primer-trimmed reads
└── multiqc/                              multiqc_report.html, multiqc_data/,
                                          summary_variants_metrics_mqc.csv,
                                          summary_assembly_metrics_mqc.csv (Illumina only)
```

Relative to the engine workdir (not `out_dir`):

```
reference/                                genome/indexes/databases, primers, nextclade_db,
                                          kraken2_db, snpeff_db, freyja_db (default)
fastp/                                    fastp JSON/HTML/log per sample
fastq/                                    nanopore per-sample FASTQs (guppyplex / variants routing)
kraken2/                                  Kraken2 reports + host-filtered reads
variants/bowtie2/                         BAMs, logs, picard_metrics, mosdepth/{genome,amplicon}
variants/freyja/{variants,demix,bootstrap}/
variants/ivar/                            variant TSV/VCF, snpeff/, bcftools_stats/
variants/ivar/consensus/bcftools/         filtered VCF, consensus FASTA, quast.consensus,
                                          pangolin/, nextclade/, base_qc/
variants/ivar/variants_long_table.csv
assembly/reads/                           canonical assembly input reads (fastp or Kraken2 route)
assembly/cutadapt/                        primer-trimmed reads, adapters.sub.fa, logs
assembly/spades/rnaviral/                 scaffolds/contigs/gfa (gzipped), bandage/,
                                          blastn/, quast.spades/, abacas/, plasmidid/
assembly/unicycler/                       scaffolds/gfa (gzipped), bandage/, blastn/,
                                          quast.unicycler/, abacas/, plasmidid/
assembly/minia/                           contigs/unitigs/h5, blastn/, quast.minia/,
                                          abacas/, plasmidid/
qc/                                       nanopore barcode/guppyplex fail TSVs
pycoqc/                                   PycoQC JSON (when sequencing_summary is set)
nanoplot/{sample}/                        NanoPlot per-sample outputs
```

**QC checklist before interpreting results** (paths are relative to the engine
workdir, except FastQC/MultiQC under `out_dir`):

- **Reads/host removal:** FastQC raw/trim and fastp JSON; Kraken2 host
  classification report (`kraken2/<sample>.kraken2.report.txt`) — a high host
  fraction or failed `min_mapped_reads` gate drops the sample downstream.
- **Mapping/variants:** Bowtie2 log and `samtools flagstat`
  (`variants/bowtie2/samtools_stats/`), mosdepth coverage
  (`variants/bowtie2/mosdepth/{genome,amplicon}/`), iVar/bcftools stats,
  `variants_long_table.csv` (check ALT_FREQ/DP/PASS), and snpEff annotations.
- **Consensus/lineages:** consensus FASTA and QUAST consensus report,
  Pangolin lineage calls, Nextclade clade/QC, Freyja deconvolution output; an
  empty lineage report usually means the sample was dropped by a QC gate.
- **Assembly:** per-assembler QUAST report, ABACAS/BLAST/plasmidID outputs,
  and Bandage graphs; contig length/identity thresholds are
  `min_contig_length` / `min_perc_contig_aligned`.
- **MultiQC:** `multiqc/multiqc_report.html` aggregates the active modules;
  fixture runs are synthetic and only meant to exercise the workflow.

## Nanopore platform (`platform = "nanopore"`)

The upstream ARTIC chain is ported as gated rules activated with
`--arg platform=nanopore` (and `--arg fastq_dir=...`). Reads are discovered
per barcode from `<fastq_dir>/<barcode>/reads.fastq.gz`; the sample→barcode
mapping comes from the `[workflow] metadata_file` TSV (mirrored as
`[config] metadata_file` for shells), and the sample domain comes from
`[[sample_groups]]` / `--samples` (engine-injected `config.samples_list`).
Fixture files: `test/fixtures/samplesheet_nanopore.tsv` and
`test/fixtures/raw_nanopore/barcode{1,2}/reads.fastq.gz` (200 reads per
barcode, clearing `min_barcode_reads = 100`).

Ported rules include `barcode_qc_manifest`, `pycoqc` (gated on
`sequencing_summary`), `artic_guppyplex` (primer-set-length window),
`kraken2_nanopore` with `nanopore_variants_reads_raw` /
`nanopore_variants_reads_kraken2` routing, `nanoplot`, `artic_minion` (gated
on `min_guppyplex_reads`), `vcfuniq_nanopore`, `bcftools_stats_nanopore`,
`filter_bam_samtools_nanopore`, `mosdepth_genome_nanopore` /
`mosdepth_amplicon_nanopore`, the corresponding Mosdepth plot rules,
`freyja_variants_nanopore`, the shared downstream snpEff/QUAST/Pangolin/
Nextclade/Freyja rules, and a dedicated `multiqc_nanopore` pass.
`variant_caller='bcftools'` (and the metagenomic protocol) use the bcftools
caller chain, while `consensus_caller='ivar'` selects the iVar consensus
branch.

## Porting notes and documented deviations

The port follows nf-core/viralrecon 3.0.0 command flags and pinned tool
versions for the default path; user-visible differences are summarized here:

- network downloads — by default `get_nextclade_dataset` downloads the
  pinned Nextclade dataset (`nextclade dataset get`); leave `nextclade_dataset`
  empty for the default or set it to a local dataset directory (e.g. `--arg
  nextclade_dataset=/path/to/dataset`) for offline/air-gapped runs. Opt-in
  downloads: `kraken2_build` (leave `kraken2_db` empty), `freyja_update`
  (leave `freyja_barcodes`/`freyja_lineages` empty), `pangolin_updatedata`
  (leave `pango_database` empty).
- **Runtime per-sample gates** — the fastp empty-reads drop is ported with
  `reads_count(...) > 0` gates; `skip_fastp=true` uses `fastp_passthrough` to
  stage raw reads at the canonical trimmed paths so `kraken2`,
  `align_bowtie2`, `align_bowtie2_hostfiltered`, `assembly_fastq` and
  `assembly_kraken2_reads` still run. `kraken2_variants_host_filter=true`
  routes unclassified reads to `align_bowtie2_hostfiltered` (Illumina) or
  `nanopore_variants_reads_kraken2` (nanopore); `kraken2_assembly_host_filter`
  toggles `assembly_kraken2_reads` vs `assembly_fastq`. Kraken2 outputs are
  compressed with `pigz` under strict shells and validated with `gzip -t`.
- **`min_mapped_reads` / zero-variant gates** — `min_mapped_reads` uses a
  strict `>` gate on the mapped count parsed from `samtools flagstat`; the
  `regex_extract` patterns encode the literal `(` as `\x28` so engines with
  quote-unaware balanced-paren scanning of grouped `when` expressions keep
  the Freyja demix/boot and platform-conditional gates balanced. Shell awk
  probes use portable `[(]` instead (never `\x28`). Zero-variant samples are
  gated on the per-sample iVar bcftools-stats record count (`> 0`) on the
  Illumina branch; the nanopore branch uses its reads/mapped gates instead.
  Dead inner `(config.platform == 'nanopore' || ...)` alternatives were
  removed from `consensus_filter`, `consensus_filter_bcftools`,
  `consensus_call` and `consensus_call_wgs`, whose outer
  `platform != 'nanopore'` made them unreachable.
- **Nanopore gates** — `min_guppyplex_reads` gates `artic_minion` and all
  downstream nanopore consumers; `barcode_qc_manifest` writes fail TSVs
  (including a placeholder `fail_guppyplex_count` header); `kraken2_nanopore`
  emits `nanopore_variants_reads_raw`/`_kraken2` routed FASTQs. ONT base
  calling (`guppy_basecaller`/`guppy_barcoder`, commercial GPU tools) is the
  structural exclusion — reads must be basecalled before the workflow.
- **Assemblers** — `assemblers` is a canonical comma-separated lowercase list
  (no spaces) of `spades`, `unicycler`, `minia`; any combination runs in one
  go (each assembler branch is gated with explicit equality disjunctions).
- **Variant/long-table behaviour** — `scripts/ivar_variants_to_vcf.py`
  carries local fixes for inherited upstream defects (PASS-only mask,
  ALT_QUAL handling, merge-AF shortcut using `0.4 < af < 0.6`). The long-table
  rules derive canonical per-sample paths from `config.samples_list`, prune
  zero-row queries, emit a header-only `SAMPLE` placeholder only when no data
  remain, and leave stale per-sample files untouched on disk; `optional =
  "any"` rules declare their builder script input so they stay reachable when
  producers are gated off.
- **Additional annotation** — `additional_annotation` accepts `.gff`,
  `.gff3`, `.gtf` and their `.gz` forms; `.gtf` is built with `-gtf22` and
  unsupported extensions fail fast.
- **Caller/consensus/QC wiring** — `variant_caller='bcftools'` (and the
  metagenomic protocol) run `call_variants_bcftools`, `norm_vcf_bcftools`,
  `consensus_filter_bcftools` and `variants_long_table_bcftools`;
  `consensus_caller='ivar'` runs the iVar consensus branch. Consensus outputs
  are canonicalised at `variants/ivar/consensus/bcftools/{sample}.consensus.fa`
  so QUAST/Pangolin/Nextclade/base-density/MultiQC rules are shared across
  callers. MarkDuplicates writes standalone marked BAMs (`markduplicates`,
  `markduplicates_wgs`) without replacing the pipeline's canonical BAM.
- **3' adapters / primer handling** — `threeprime_adapters=true` uses cutadapt
  `-a/-A` instead of `-g/-G`; `skip_noninternal_primers=true` passes
  `reference/primers.fa` through unchanged.
- **Publish-only flags** — `save_unaligned` and `save_reference` are not
  ported as gates: `save_unaligned` is a documented no-op (intermediates are
  kept as declared outputs) and reference files remain under `reference/`
  (FastQC/MultiQC outputs follow `out_dir`).
- **Other deviations** — `min_contig_length`/`min_perc_contig_aligned` are
  applied directly as filters; condensed conda envs merge several upstream
  processes; QUAST/ABACAS/Bandage inputs use config-gated file availability;
  placeholder artifacts (`: > {sample}.scaffolds.fa`) stand in where upstream
  would drop an empty assembly; fail-mapped reporting
  (`fail_mapped_reads_mqc.tsv` / `fail_mapped_samples_mqc.tsv`) is emitted by
  the MultiQC rule. All 104 rule shells use strict `set -euo pipefail`; 88 of
  104 use per-run `mktemp -d` scratch with an `EXIT` trap (the remaining 16 do
  not use a per-run scratch directory), and in-place compression uses
  overwrite-safe `gzip -f`/`pigz -f`. Reference index/annotation/database,
  gated-read, assembly, and assembly-QC rules clear stale outputs, stage into
  per-run scratch, and validate tool outputs fail-closed before publishing.
  The gated phase-3 shells also correct upstream CLI/contract mismatches:
  pycoQC uses `--json_outfile`, NanoPlot uses `--fastq`/`--outdir`/`--threads`,
  unassigned barcodes are reported at `>= min_barcode_reads`, `cat_fastq`
  requires each FASTQ's line count to be divisible by 4 (a line-count block
  check, not full `@`/`+` record-structure validation) while accepting a
  valid zero-record gzip, `fastp` accepts its legitimate 0-byte outputs when
  no reads are written (validating gzip whenever non-empty), `snpeff_ann`
  accepts the upstream HTML-fragment summary (no `<html>` wrapper), and
  absolute input paths such as `--arg raw_dir=/data/project/reads` are
  preserved rather than prefixed with the working directory. That absolute
  path sweep covers the 24 phase-3 rules, and all 18 assembly/QC/plot/Nextclade
  rules now resolve or space-safely expand their placeholder paths explicitly;
  every declared output is guarded against input deletion and cleared before
  any input content is read. No rule prefixes placeholder paths with `$wd/` or
  `$PWD/` (a static guard forbids bare, quoted, and braced forms such as
  `$wd/{...}`, `"$wd"/{...}`, and `${wd}/{...}`), and those 18 rules also
  stage scratch under `${TMPDIR:-/tmp}` via per-rule `mktemp -d` + `EXIT`
  traps. `freyja_update` publishes only its three declared database outputs,
  discarding upstream extra files with the per-run scratch directory.
- **Gated-rule hardening and portability fixes** — the 12 phase-1 gated
  rules (`consensus_call`, `consensus_call_wgs`, `consensus_filter`,
  `consensus_filter_bcftools`, `consensus_ivar`, `consensus_ivar_wgs`,
  `snpeff_ann`, `snpsift_extract`, `pangolin`, `pangolin_run_updated`,
  `nextclade`, `plot_base_density`) use strict `set -euo pipefail`, a
  resolved-path `assert_not_input` guard for every output before any clear,
  guarded `rm -f --` stale-output clearing, per-rule private `mktemp -d`
  scratch under `${TMPDIR:-/tmp}` with an `EXIT` trap, fail-closed input
  (`-s`, `gzip -t`, FASTA header, database dir) and output validation, and
  `mv --` publish. `barcode_qc_manifest`'s `fastq_dir` pattern is
  `barcode*/*.fastq.gz` so engines that require at least one directory
  match accept the nested barcode layout. `untar_kraken2_db` is POSIX
  portable: it omits GNU-only `tar -a` (both GNU and BSD tar auto-detect
  compression on read) and counts top-level archive prefixes with
  `sed`/`awk` instead of GNU `grep -o -P`, preserving upstream
  `--strip-components 1` semantics for single-prefix tarballs.

## Branch coverage and live-run scope

`test/branch_coverage_inventory.json` is the machine-readable inventory of
all 104 rules: exact `when` expressions, config/runtime gate atoms,
live-default classification, executed-test modules, engine scenarios and
hardened-rule evidence. `test/test_branch_coverage_inventory.py` parses
`main.oxoflow` and fails when any rule, gate, config default, default-plan
classification, runtime-skip reason or cited test evidence drifts. Every rule
is executed by at least one production-shell test module with deterministic
stubs/fixtures (no rule is unreferenced/unexecuted).

### What the default live run executes

- The host live run at base commit `11ee5ee8` (2 samples, defaults below)
  reported `66 succeeded, 14 skipped, 0 failed` with exit code 0. The 48
  rules planned by default comprise 41 distinct executed rules (66
  successful invocations including per-sample instances) and 7 runtime-skipped
  rules (2 samples each = the 14 skipped attempts, all `condition evaluated
  to false`). The other 56 rules are statically gated off by the default
  config (nanopore-only, metagenomic-only, alternate callers/consensus/
  assemblers, database update/build branches, opt-in flags such as
  MarkDuplicates, plasmidID, host-filtered alignment, pycoQC, additional
  annotation, gunzip); each is enabled in a truth-table config scenario and
  would need a matching profile and staged inputs to run live.
- The 7 runtime-skipped rules are `consensus_call`, `consensus_filter`,
  `nextclade`, `pangolin`, `plot_base_density`, `snpeff_ann` and
  `snpsift_extract`. Each carries the Illumina runtime atom
  `regex_extract('variants/ivar/{sample}.bcftools_stats.txt',
  'SN\s*0\s*number\sof\srecords:\s*(\d+)', 1) > 0` in addition to
  `mapped_reads > min_mapped_reads`. The shipped live fixture produces zero
  variant records, so that atom is false for both samples (7 rules x 2
  samples = 14 skipped attempts). To execute them live, supply a
  variant-bearing fixture/dataset whose bcftools-stats output reports
  `SN 0 number of records: N` with `N > 0` while mapped reads remain above
  `min_mapped_reads` (for the nanopore branch, reads above
  `min_guppyplex_reads` plus staged Nextclade/Pangolin reference
  directories; the host profile's staged Nextclade/Pangolin reference data
  are unused on Illumina because these rules are runtime-gated off).
- **Default config/profile check:** the host live config snapshot is
  `platform=illumina`, `protocol=amplicon`, skip flags false and
  `fastq_dir=test/fixtures/raw_nanopore`. This is a host profile choice, not
  a repo default defect: `fastq_dir` is read only on the nanopore branch
  (`barcode_qc_manifest` and nanopore FASTQ globs), while the Illumina
  default consumes `raw_dir=test/fixtures/raw` and matches the shipped
  Illumina fixtures. Upstream leaves platform/protocol/fastq_dir unset; the
  port's documented `illumina`/`amplicon` defaults are intentional. The host
  profile's `fastq_dir` override is inert on Illumina; repo defaults and host
  profile arguments were not changed.

### Gated branches exercised by executed stub/fixture tests

- **Shell-level execution:** production shells are extracted from
  `main.oxoflow` and run under `bash` with deterministic boundary stubs and
  minimal fixtures. Phase 1 adds executed coverage for all 12 hardened gated
  rules (`consensus_call`/`_wgs`, `consensus_filter`/`_bcftools`,
  `consensus_ivar`/`_wgs`, `snpeff_ann`, `snpsift_extract`, `pangolin`,
  `pangolin_run_updated`, `nextclade`, `plot_base_density`) in
  `test_rule_consensus.py`, `test_rule_variants.py`,
  `test_rule_branch_coverage_phase4.py` and
  `test/check_engine_runs.py:scenario_gated_variant_consensus_family`.
  Assertions cover exact consensus FASTA records/headers, filtered VCF
  gzip records and `.tbi`, caller-specific `--include` expressions, Pangolin
  and Nextclade CSV columns/rows, SnpEff VCF/CSV/summary/record counts,
  SnpSift header/rows, base-count TSV and `N_run` numeric values, PDF magic
  bytes, private scratch cleanup, and fail-closed rejection of missing,
  corrupt gzip, header-only/empty-malformed outputs. Failure/rerun tests seed
  stale outputs and verify they are cleared before writes; mutation tests
  remove the stale-clear or an output guard and confirm the tests fail.
  `assert_not_input` is tested for every output of each hardened rule with a
  mutation that deletes the input when the guard is neutered.
- **Engine-level runtime gates:** `test/check_engine_runs.py` runs real
  `oxo-flow` with conda environments stripped and external tools replaced by
  stubs. `scenario_gated_variant_consensus_family` exercises variant-record
  `> 0` true/false (including zero-variant skips for all rules with that
  atom), mapped-read `> min_mapped_reads` equality/true/false, and nanopore
  `reads_count > min_guppyplex_reads` true/false. The new
  `scenario_fastp_empty_reads_gate` exercises `reads_count('fastp/...') > 0`
  both ways for `kraken2`, `align_bowtie2`, `align_bowtie2_hostfiltered`,
  `assembly_fastq` and `assembly_kraken2_reads` (zero-record valid gzip
  fastp outputs skip; one-read outputs run). Existing scenarios cover Freyja
  mapped/read gates, Mosdepth/plot filters, nanopore outputs and reference/
  assembly gates.
- **Static gate truth table:** `test/test_branch_truth_table.py` evaluates all
  real `when` expressions (runtime atoms deferred) against an independent
  intended-gating model over 53 config scenarios; every gated rule is
  required to be observed both true and false. It also runs an engine
  dry-run spot-check on a combined multi-gate config and an engine
  gate-removal mutation test; `scenario_gated_variant_consensus_family`
  additionally removes the runtime variant-record atom from `snpeff_ann`
  and confirms the zero-variant fixture then executes it.
- **What remains stubbed/static:** engine scenarios do not build conda
  environments and replace external binaries (bcftools, samtools, bedtools,
  iVar, snpEff, SnpSift, Pangolin, Nextclade, Freyja, mosdepth, Rscript plot
  scripts, assembly/QC tools, etc.) with deterministic stubs; real tool
  scientific output, network-dependent database builds/downloads and
  commercial ONT basecalling (`guppy`/`guppy_barcoder`, a structural exclusion)
  are not executed here. Engine scenarios run on CI's pinned engine v0.36.1
  and locally on v0.38.1; runtime-gated fixtures stage every declared source
  input so v0.36.1's pre-gate missing-source preflight cannot mask gate
  evaluation (v0.38.1 prunes unreachable rules at plan time instead). The
  inventory records per-rule shell modules and engine scenarios so the
  executed-vs-stubbed boundary is explicit.

## Test

```bash
bash test/run.sh
```

The suite requires `bash`, `oxo-flow` on `PATH` or via `OXO=`, and
Python 3.11+ with `pandas`, `numpy`, `scipy` and `biopython` for the executed
script/rule tests (`PYTHON=...` selects the interpreter; CI installs them into
a venv). It runs:

- `oxo-flow validate`, `lint`, default `dry-run`/`debug`, and a branch plan
  matrix (`skip_fastp`, Kraken2 host-filter toggles, `skip_kraken2`,
  `threeprime_adapters`, `skip_noninternal_primers`, `additional_annotation`,
  Pangolin/Nextclade/Freyja skip flags, nanopore platform and alternative
  assemblers).
- Offline executed rule-shell tests (`test/test_rule_*.py`, `test_harness.py`
  and the regression modules) that extract the real shells from
  `main.oxoflow`, stub external tools, and assert outputs, numeric long-table
  values, failure injection, stale-output cleanup and rerun behaviour
  (including stale per-sample files in variant/Pangolin directories).
- Real-engine minimal execution tests (`test/check_engine_runs.py`) over
  selected production rules with boundary stubs, including the gated
  variant/consensus/annotation/plot family and empty-fastp reads gate, plus
  numeric script tests (`test/test_scripts.py`) and static/env-pin checks.
- Branch-coverage inventory drift tests
  (`test/test_branch_coverage_inventory.py` against
  `test/branch_coverage_inventory.json`) and the 53-scenario static gate
  truth table plus engine spot-checks/mutations
  (`test/test_branch_truth_table.py`); gated-rule hardening and
  input-inside-output guard mutations are in
  `test/test_rule_branch_coverage_phase4.py`, `test/test_rule_consensus.py`
  and `test/test_rule_variants.py`.

CI pins the oxo-flow v0.36.1 release asset with its SHA-256. The suite is
offline (no network) and does not build conda environments; stub-executed
branches prove DAG wiring, shell logic, option mapping and fail-closed
behaviour, not the scientific output of replaced binaries.

**Non-destructive:** before cleaning the tree, `test/run.sh` backs up any
existing `results/`, `.oxo-flow/` and `logs/` to a sibling backup directory
and restores them on exit (including on failure), so it is safe to run in a
checkout containing real results. Paths are preserved by their full relative
path (nested paths are not collapsed to a basename), and restoration is
fail-closed: if any path cannot be restored, the backup is retained and
reported and the suite exits non-zero (preserving a failing test's status).
`test/preserve_outputs_test.sh` verifies this in a private sandbox and runs
first, including backup/restore failure injection in the helper and
through the real `test/run.sh`.

## Source

- Upstream: [`nf-core/viralrecon`](https://github.com/nf-core/viralrecon) @
  tag `3.0.0` (commit
  `395079f1d24dce731ac22e03d7a5e71f110103fc`)
- Upstream license: MIT (preserved verbatim at
  [LICENSE.upstream](LICENSE.upstream))
- Created 2026-08-15; this workflow may lag behind upstream releases.
- Attribution details: [NOTICE.md](NOTICE.md)

## License

This workflow is Apache-2.0 (see [LICENSE](LICENSE) and
[NOTICE](NOTICE.md)). It is a port of nf-core/viralrecon, which is MIT
licensed — the upstream license is preserved verbatim at
[LICENSE.upstream](LICENSE.upstream).
