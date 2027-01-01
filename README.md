# oxo-flow-viralrecon — Viral assembly and intrahost variant calling for Illumina and Oxford Nanopore amplicon data

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-viralrecon-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

> Official port of [`nf-core/viralrecon`](https://github.com/nf-core/viralrecon) @ `3.0.0` — the same analysis steps and command flags for the default path, invoked through oxo-flow, with tool-version, resource, output-layout and unported-parameter deviations enumerated under [Fidelity and deviations](#fidelity-and-deviations). Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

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
the files shipped in `reference/fixtures/` and `test/fixtures/` are test
fixtures, so replace them with real data before running. The configured
reference sources are the only reference inputs: `stage_fasta`, `stage_gff`
and `stage_primer_bed` validate them and copy them to the canonical work
paths (`reference/genome.fa`, `reference/genome.gff`,
`reference/primers.bed`) consumed by every downstream rule; when the
corresponding `*_ends_gz` flag is `true`, `gunzip_fasta`, `gunzip_gff` and
`gunzip_primer_bed` decompress the configured `.gz` source to the same
canonical paths instead. Passing `--arg fasta=... --arg gff=...
--arg primer_bed=...` (or editing `[config]`) therefore changes every
consumer; a custom reference never silently falls back to the shipped
fixture.

- reference genome FASTA (`config.fasta`, default
  `reference/fixtures/genome.fa`) and annotation GFF/GTF (`config.gff`,
  default `reference/fixtures/genome.gff`) — uncompressed, or set
  `fasta_ends_gz` / `gff_ends_gz` to `true` to gunzip the configured source
- primer scheme BED (`config.primer_bed`, default
  `reference/fixtures/primers.bed`) for the amplicon protocol
- Kraken2 host-removal database as a tar.gz, or an already extracted plain
  directory (`config.kraken2_db`, default `reference/kraken2_db.tar.gz`; the
  fixture is a stub — use a real database for real data)
- Pangolin data directory (`config.pango_database`) and Freyja barcodes /
  lineages files (`config.freyja_barcodes` / `config.freyja_lineages`; the
  shipped fixtures are minimal real-schema tables — a `usher_barcodes`-style
  CSV with `REF+POS+ALT` mutation columns and a JSON lineages list — for real
  runs stage the upstream database or leave them empty for `freyja_update`)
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

**(b) Compute** — the unmerged rules use the upstream `withLabel` profiles
(`process_single` 1c/6 GB, `process_low` 2c/12 GB, `process_medium` 6c/36 GB,
`process_high` 12c/72 GB); merged rules combine several upstream processes
into one rule request, and the resource consolidations/deviations are listed
in the fidelity table below. The heaviest rules need up to **12 CPUs / 72 GB
per rule**. The oxo-flow resource pool queues work rather than oversubscribing.

**(c) Tool delivery / environments** — conda environments with pinned
versions (`envs/*.yaml`, conda-forge + bioconda channels, channel-qualified
exact pins). Pin closures and a few unavoidable runtime-version deviations
from the upstream module environment files (for example MultiQC 1.21 and
R 4.3.3) are listed in the fidelity table below; the main bioinformatics
tools otherwise follow the upstream 3.0.0 module pins. **Conda or mamba is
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

The examples pass real reference/database paths and are staged into the
canonical work paths, so every reference consumer uses the files above. A
no-argument run (`oxo-flow run main.oxoflow --samples first:1`) still runs the
shipped fixtures from `reference/fixtures/`.

The examples keep the default `out_dir` (`results/`); pass `--arg out_dir=<dir>`
to relocate the outputs of only the 5 rules that honor it (`fastqc_raw`,
`fastqc_trim`, `fastqc_primers`, `multiqc`, `multiqc_nanopore`). The other 110
rules ignore `out_dir`: 109 declare workflow-relative outputs under the engine
workdir (`fastp/`, `kraken2/`, `variants/`, `assembly/`, `reference/`,
`fastq/`, `qc/`, `pycoqc/`, `nanoplot/`), and `freyja_update` writes under
`freyja_db_name` (default `reference/freyja_db`).

Notes:

- For gzip-compressed references add `--arg fasta_ends_gz=true` (and/or
  `gff_ends_gz=true`, `primer_bed_ends_gz=true`); the gunzip steps decompress
  the configured `.gz` source to the canonical `reference/genome.fa`,
  `reference/genome.gff` and `reference/primers.bed` paths consumed
  downstream. Uncompressed configured references are copied there by
  `stage_fasta`, `stage_gff` and `stage_primer_bed`.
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
| `out_dir` | "results" | directory; output prefix for only the 5 rules that honor it (`fastqc_raw`, `fastqc_trim`, `fastqc_primers`, `multiqc`, `multiqc_nanopore`). The other 110 rules ignore it: 109 declare workflow-relative outputs under the engine workdir (`fastp/`, `kraken2/`, `variants/`, `assembly/`, `reference/`, ...) and `freyja_update` writes under `freyja_db_name` (default `reference/freyja_db`) |
| `platform` | "illumina" | `illumina` (default) or `nanopore` |
| `protocol` | "amplicon" | `amplicon` (default) or `metagenomic` (shotgun; derives `variant_caller=bcftools` automatically) |
| `fastq_dir` | "test/fixtures/raw_nanopore" | directory; nanopore input root containing `<barcode>/reads.fastq.gz` (e.g. `barcode1/reads.fastq.gz`) |
| `sequencing_summary` | (empty) | path; optional ONT `sequencing_summary.txt` (enables PycoQC) |
| `metadata_file` | "test/fixtures/samplesheet_nanopore.tsv" | path; sample-to-barcode TSV (`sample<TAB>barcode`) for nanopore; mirrored from `[workflow] metadata_file` so shells can read it — update BOTH when changing the mapping |
| `multiqc_title` | (empty) | string; passed to MultiQC `--title` when non-empty |
| `primer_set_version` | 400 | int; ARTIC primer-set version; 1200 -> guppyplex 250-1500 bp, otherwise 400-700 bp |
| `min_barcode_reads` | 100 | int; strict `>` gate on barcode directory read count before `artic_guppyplex` (low-read barcodes are excluded from guppyplex); barcode-QC manifest flags `< min_barcode_reads` |
| `min_guppyplex_reads` | 10 | int; strict `>` gate on guppyplex output read count (artic_minion and downstream nanopore consumers); `guppyplex_qc` reports samples with `< min_guppyplex_reads` guppyplex reads |
| `skip_pycoqc` | false | bool; skip PycoQC (nanopore) |
| `skip_nanoplot` | false | bool; skip NanoPlot (nanopore) |
| `artic_minion_model` | (empty) | string; artic minion `--model` (empty = default model) |
| `artic_minion_model_dir` | (empty) | path; artic minion `--model-dir` (empty = `$(which artic)/models`) |

#### Reference files, databases and network

| key | default | allowed / units / notes |
|---|---|---|
| `fasta` | "reference/fixtures/genome.fa" | path; reference genome FASTA; staged/copied to `reference/genome.fa` by `stage_fasta` (or gunzipped by `gunzip_fasta` when `fasta_ends_gz=true`) and consumed from there |
| `gff` | "reference/fixtures/genome.gff" | path; annotation GFF/GTF; staged to `reference/genome.gff` by `stage_gff` (or `gunzip_gff`); `build_snpeff_db` dispatches `.gtf`→`-gtf22`/`genes.gtf` and other extensions→`-gff3`/`genes.<ext>` with DB name from the FASTA basename |
| `primer_bed` | "reference/fixtures/primers.bed" | path; amplicon primer-scheme BED; staged to `reference/primers.bed` by `stage_primer_bed` (or `gunzip_primer_bed`) |
| `fasta_ends_gz` | false | bool; `gunzip_fasta` decompresses the configured FASTA to `reference/genome.fa` instead of `stage_fasta` |
| `gff_ends_gz` | false | bool; `gunzip_gff` decompresses the configured GFF/GTF to `reference/genome.gff` instead of `stage_gff` |
| `primer_bed_ends_gz` | false | bool; `gunzip_primer_bed` decompresses the configured primer BED to `reference/primers.bed` instead of `stage_primer_bed` |
| `kraken2_db` | "reference/kraken2_db.tar.gz" | path; Kraken2 database tar.gz (extracted by `untar_kraken2_db`) or a plain directory (symlinked as `reference/kraken2_db`) used for host removal; empty leaves the DB to the opt-in `kraken2_build` download |
| `kraken2_db_name` | "human" | string; library name downloaded by `kraken2_build` when `kraken2_db` is empty (`human`) |
| `nextclade_dataset` | (empty) | path; pre-staged local Nextclade dataset directory copied into `reference/nextclade_db` (offline/air-gapped); empty downloads the pinned dataset (`nextclade dataset get`) |
| `nextclade_dataset_name` | "sars-cov-2" | string; Nextclade dataset name (`sars-cov-2`) |
| `nextclade_dataset_tag` | "2024-10-17--16-48-48Z" | string; Nextclade dataset tag (`2024-10-17--16-48-48Z`) |
| `pango_database` | "test/fixtures/refs/pangolin_db" | path; Pangolin data directory; empty enables the opt-in `pangolin_updatedata` download |
| `freyja_barcodes` | "test/fixtures/refs/freyja_barcodes.csv" | path; Freyja barcode table (CSV in `usher_barcodes` schema: lineage index column + `REF+POS+ALT` mutation columns; shipped fixture is a minimal 3-lineage table; CSV mutation columns are cross-checked against variant rows); empty enables the opt-in `freyja_update` download |
| `freyja_db_name` | "reference/freyja_db" | path; output directory for `freyja_update` downloads (`reference/freyja_db`) |
| `freyja_lineages` | "test/fixtures/refs/freyja_lineages.json" | path; Freyja curated lineages JSON list (must be JSON; CSV not accepted by `freyja --meta`; shipped fixture covers the three fixture lineages); empty enables the opt-in `freyja_update` download |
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
| `save_mpileup` | false | bool; when true emit the caller mpileup: `variants/ivar/{sample}.mpileup` for iVar (`save_mpileup_ivar`) or `variants/bcftools/{sample}.orig.mpileup.gz` for bcftools/metagenomic (`save_mpileup_bcftools`, produced by a second mpileup pass rather than a tee); when false neither file is created |
| `save_unaligned` | false | bool; upstream publish-only flag; not ported as gates (documented no-op) |
| `save_trimmed_fail` | false | bool; keep fastp failed-read outputs |
| `filter_duplicates` | false | bool; when `skip_markduplicates=false`, passed to Picard MarkDuplicates as `REMOVE_DUPLICATES`; the MarkDuplicates BAM then feeds all downstream variant/consensus/mosdepth/metrics/Freyja rules via `route_analysis_markdup` |
| `skip_variants` | false | bool; skip variant calling |
| `skip_picard_metrics` | false | bool |
| `skip_markduplicates` | true | bool; default true; when false, `markduplicates`/`markduplicates_wgs` run and `route_analysis_markdup` feeds the MarkDuplicates BAM/BAI to all downstream analysis consumers (upstream `workflows/viralrecon.nf:403-411`); when true, `route_analysis_plain` forwards the pre-MarkDuplicates BAM |
| `skip_mosdepth` | false | bool |
| `skip_ivar_trim` | false | bool; when true `ivar_trim`/`bam_sort_index_trimmed` are skipped and `route_pre_markdup_untrimmed` feeds the untrimmed sorted BAM to `route_analysis_plain`/MarkDuplicates and every downstream rule (upstream `workflows/viralrecon.nf:385-400`) |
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

Where outputs land depends on the rule. Only 5 of the 115 rules honor
`out_dir` (default `results/`): `fastqc_raw`, `fastqc_trim`,
`fastqc_primers`, `multiqc` and `multiqc_nanopore`. The other 110 rules do not:
109 declare workflow-relative outputs under the engine workdir (`fastp/`,
`fastq/`, `kraken2/`, `variants/`, `assembly/`, `reference/`, `qc/`,
`pycoqc/`, `nanoplot/`), and `freyja_update` writes under `freyja_db_name`
(default `reference/freyja_db`). The layout follows the upstream 3.0.0
`publishDir` names for the audited default-path outputs (including Illumina
mosdepth, Freyja boot and PycoQC), but it is not a byte-for-byte mirror of
every upstream `publishDir`: renamed and omitted upstream outputs, and the
remaining nanopore path differences, are enumerated in
[Fidelity and deviations](#fidelity-and-deviations). `--arg out_dir=<dir>`
only relocates the FastQC and MultiQC outputs; the workdir-relative paths
below are unaffected.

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
reference/                                staged canonical genome.fa/genome.gff/primers.bed,
                                          genome indexes, genome.sizes, primers.fa,
                                          nextclade_db, kraken2_db, snpeff_db,
                                          snpeff.config, freyja_db (default)
fastp/                                    fastp JSON/HTML/log per sample
fastq/                                    nanopore per-sample FASTQs (guppyplex / variants routing)
kraken2/                                  Kraken2 reports + host-filtered reads
variants/bowtie2/                         sorted / pre_markdup / markduplicates / analysis BAMs
                                          and BAIs, logs, picard_metrics/,
                                          samtools_stats/, mosdepth/_work/{genome,amplicon}/,
                                          mosdepth/{genome,amplicon}/ (published coverage dirs)
variants/freyja/{variants,demix,bootstrap}/
                                          demix {sample}.tsv; bootstrap {sample}_lineages.csv,
                                          {sample}_summarized.csv, {sample}_lineages.pdf,
                                          {sample}_summarized.pdf
variants/ivar/                            variant TSV/VCF, {sample}.mpileup when save_mpileup,
                                          snpeff/, bcftools_stats/
variants/ivar/consensus/bcftools/         filtered VCF, consensus FASTA, quast.consensus,
                                          pangolin/, nextclade/, base_qc/
variants/bcftools/                        {sample}.orig.mpileup.gz when save_mpileup
variants/bcftools_stats/                  bcftools stats (bcftools/metagenomic/nanopore)
variants/ivar/variants_long_table.csv
assembly/reads/                           canonical assembly input reads (fastp or Kraken2 route)
assembly/cutadapt/                        primer-trimmed reads, adapters.sub.fa, logs
assembly/spades/rnaviral/                 scaffolds/contigs/gfa (gzipped), bandage/,
                                          blastn/, quast.spades/, abacas/, plasmidid/
assembly/unicycler/                       scaffolds/gfa (gzipped), bandage/, blastn/,
                                          quast.unicycler/, abacas/, plasmidid/
assembly/minia/                           contigs/unitigs/h5, blastn/, quast.minia/,
                                          abacas/, plasmidid/
qc/                                       nanopore barcode/guppyplex fail TSVs;
                                          qc/barcode_reads/{sample}.count.txt
pycoqc/                                   pycoqc.html and pycoqc.json (when sequencing_summary is set)
nanoplot/{sample}/                        NanoStats.txt (only declared NanoPlot output; see deviations)
```

The Illumina mosdepth rules write upstream-named per-sample files
(`{sample}.mosdepth.summary.txt`, `{sample}.mosdepth.global.dist.txt`,
`{sample}.per-base.bed.gz`, `{sample}.regions.bed.gz`) into the internal
`variants/bowtie2/mosdepth/_work/{genome,amplicon}/` step directory;
`plot_mosdepth_genome` / `plot_mosdepth_amplicon` publish the upstream
`*.coverage.{tsv,pdf}`, `all_samples.mosdepth.coverage.tsv` and (when the R
script can produce one) `all_samples.mosdepth.heatmap.{tsv,pdf}` files into
`variants/bowtie2/mosdepth/{genome,amplicon}/` and copy the summaries beside
them. When no selected sample passes its gates the output directory is
created empty (no sentinel TSV/PDF).

**QC checklist before interpreting results** (paths are relative to the engine
workdir, except FastQC/MultiQC under `out_dir`):

- **Reads/host removal:** FastQC raw/trim and fastp JSON; Kraken2 host
  classification report (`kraken2/<sample>.kraken2.report.txt`) — a high host
  fraction or failed `min_mapped_reads` gate drops the sample downstream.
- **Mapping/variants:** Bowtie2 log and `samtools flagstat`
  (`variants/bowtie2/samtools_stats/`), mosdepth coverage
  (`variants/bowtie2/mosdepth/{genome,amplicon}/`), iVar/bcftools stats,
  `variants_long_table.csv` (check ALT_FREQ/DP/PASS), and snpEff annotations.
  When `skip_markduplicates=false`, the `*.analysis.sorted.bam` copy routed
  from `markduplicates`/`markduplicates_wgs` is the BAM used by variant
  calling, consensus, mosdepth, Picard metrics and Freyja.
- **Consensus/lineages:** consensus FASTA and QUAST consensus report,
  Pangolin lineage calls, Nextclade clade/QC, Freyja deconvolution output.
  `freyja_demix`/`freyja_boot` fail closed (nonzero, outputs cleared, Freyja
  not invoked) when a sample's iVar TSV has no usable variant rows (numeric
  POS/ALT_FREQ), when a CSV barcode table's mutation columns overlap no
  variant row, and when Freyja's output lacks real `lineages`/`abundances`
  rows (demix) or quantile CSV rows (boot). Freyja ignores the iVar PASS
  column and reads ALT_FREQ of every row (upstream has no zero-variant
  filter); an all-`PASS=FALSE` TSV with usable rows therefore still runs. An
  absent Freyja result means the rule did not run or failed; it is not a
  silently dropped sample.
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

Before guppyplex, `barcode_read_count` counts records in each selected
barcode directory into `qc/barcode_reads/{sample}.count.txt`; `artic_guppyplex`
declares `depends_on = ["barcode_read_count"]` (the engine does not infer an
edge from `regex_extract()`) and runs only when that count is strictly
greater than `min_barcode_reads` (`regex_extract(...) > config.min_barcode_reads`),
matching upstream `workflows/viralrecon.nf:839-851`; low-read barcodes are
reported by `barcode_qc_manifest` and never enter guppyplex. `guppyplex_qc`
then computes `qc/fail_guppyplex_count_samples_mqc.tsv` from the actual
per-sample guppyplex output read counts (`fastq/{sample}.fastq.gz`) below
`min_guppyplex_reads`, instead of emitting a placeholder table.

Ported rules include `barcode_qc_manifest`, `barcode_read_count`, `pycoqc`
(gated on `sequencing_summary`, publishing both `pycoqc/pycoqc.html` and
`pycoqc/pycoqc.json`), `artic_guppyplex` (primer-set-length window),
`guppyplex_qc`, `kraken2_nanopore` with `nanopore_variants_reads_raw` /
`nanopore_variants_reads_kraken2` routing, `nanoplot`, `artic_minion` (gated
on `min_guppyplex_reads`), `vcfuniq_nanopore`, `bcftools_stats_nanopore`,
`filter_bam_samtools_nanopore`, `mosdepth_genome_nanopore` /
`mosdepth_amplicon_nanopore`, the corresponding Mosdepth plot rules,
`freyja_variants_nanopore`, the shared downstream snpEff/QUAST/Pangolin/
Nextclade/Freyja rules, and a dedicated `multiqc_nanopore` pass.
`variant_caller='bcftools'` (and the metagenomic protocol) use the bcftools
caller chain, while `consensus_caller='ivar'` selects the iVar consensus
branch. Nanopore outputs under `variants/artic_minion/`, `variants/mosdepth/`
and `variants/bcftools_stats/` (and their documented sentinels) differ from
upstream `publishDir` paths and are listed in
[Fidelity and deviations](#fidelity-and-deviations).

## Fidelity and deviations

This port targets nf-core/viralrecon `3.0.0`
(`395079f1d24dce731ac22e03d7a5e71f110103fc`) for the default
Illumina/amplicon path and ports the other branches as `when`-gated rules.
Commands and flags follow the upstream module scripts for the default path,
with local fail-closed fixes listed below; it is not a byte-for-byte copy of
upstream. Tool-pin, resource, output and input-mode differences are tabulated
here. All 115 rule shells use strict `set -euo pipefail`; 107 of 115 use
per-run `mktemp -d` scratch with an `EXIT` trap (the remaining 8 do not use a
per-run scratch directory), and in-place compression uses overwrite-safe
`gzip -f`/`pigz -f`. Reference index/annotation/database, gated-read, assembly,
and assembly-QC rules clear stale outputs, stage into per-run scratch, and
validate tool outputs fail-closed before publishing. No host-private mirrors,
credentials or tokens are referenced; network helpers use public upstream
URLs only.

### Reference, routing and caller fidelity

- **Configured references are staged and honored everywhere (P1-1).**
  `config.fasta`, `config.gff` and `config.primer_bed` default to
  `reference/fixtures/{genome.fa,genome.gff,primers.bed}` (test fixtures).
  `stage_fasta`, `stage_gff` and `stage_primer_bed` validate the configured
  source and copy it to canonical `reference/genome.fa`,
  `reference/genome.gff` and `reference/primers.bed`, which every consumer
  reads; when `fasta_ends_gz`/`gff_ends_gz`/`primer_bed_ends_gz` is true,
  `gunzip_fasta`/`gunzip_gff`/`gunzip_primer_bed` decompress the configured
  `.gz` source to the same canonical paths. No downstream rule reads a literal
  fixture path, so `--arg fasta=... --arg gff=... --arg primer_bed=...`
  changes every consumer; upstream
  `subworkflows/local/prepare_genome_illumina/main.nf:39-75,104-125` chains
  the supplied `fasta`/`gff`/`primer_bed` files directly.
- **`skip_ivar_trim=true` routes all downstream rules (P2-1).**
  `route_pre_markdup_trimmed` passes the iVar-trimmed sorted BAM into
  `{sample}.pre_markdup.sorted.bam`, while `route_pre_markdup_untrimmed`
  passes the plain sorted BAM when `skip_ivar_trim=true` (or non-amplicon).
  `route_analysis_plain` / `route_analysis_markdup` expose
  `{sample}.analysis.sorted.bam` to all 14 downstream variant, consensus,
  mosdepth, metrics and Freyja rules. Skipping trim therefore reroutes the
  full chain to untrimmed reads instead of making it unreachable, matching
  upstream `workflows/viralrecon.nf:385-400`.
- **Duplicate filtering feeds downstream analysis (P2-2).**
  `skip_markduplicates=false` enables `markduplicates` (amplicon) or
  `markduplicates_wgs` (metagenomic); `filter_duplicates=true` passes
  `REMOVE_DUPLICATES=true` to that Picard MarkDuplicates rule (it does not
  modify a separate variant-caller output). The marked BAM/BAI is routed by
  `route_analysis_markdup` into every downstream analysis consumer; with
  `skip_markduplicates=true`, `route_analysis_plain` forwards the
  pre-MarkDuplicates BAM. This matches upstream
  `workflows/viralrecon.nf:403-411` and `conf/modules_illumina.config:283-300`.
  MarkDuplicates runs after iVar primer trimming on the amplicon path and on
  the sorted BAM otherwise; no UMI-aware deduplication flow is ported beyond
  this MarkDuplicates branch.
- **Nanopore `min_barcode_reads` gate before guppyplex (P2-3).**
  `barcode_read_count` produces `qc/barcode_reads/{sample}.count.txt`;
  `artic_guppyplex` declares `depends_on = ["barcode_read_count"]` so the
  producer is ordered before the runtime gate on a clean tree, and runs only
  when the count is strictly `> min_barcode_reads` (upstream
  `workflows/viralrecon.nf:839-851`). `guppyplex_qc` derives
  `qc/fail_guppyplex_count_samples_mqc.tsv` from guppyplex output counts
  `< min_guppyplex_reads`; `artic_minion` and downstream consumers keep the
  strict `reads_count(...) > min_guppyplex_reads` gate
  (`workflows/viralrecon.nf:880-906,923`). Barcode-count failures are `<
  min_barcode_reads`; unassigned-barcode reporting stays `>=
  min_barcode_reads`.
- **snpEff DB build supports GFF3 and GTF with basename naming (P2-4).**
  `build_snpeff_db` derives the database name from the `config.fasta`
  basename, links `snpeff_db/genomes/<db>.fa` and
  `snpeff_db/<db>/genes.<ext>`, writes `<db>.genome : <db>` to
  `reference/snpeff.config`, uses `-gtf22`/`genes.gtf` for `.gtf`/`.GTF`
  inputs and `-gff3`/`genes.<ext>` otherwise, and `snpeff_ann` reads the DB
  name from that config (upstream
  `modules/local/snpeff/build/main.nf:21-58`). `additional_annotation`
  retains its own format dispatch and `genome`-named database under
  `reference/snpeff_db_additional`.
- **Freyja fail-closed guards and upstream boot names (P2-5, follow-up).**
  `freyja_demix`, `freyja_demix_updated`, `freyja_boot` and
  `freyja_boot_updated` clear stale outputs and fail closed (nonzero) when the
  variants TSV has no usable data row (numeric POS and ALT_FREQ). Real iVar
  output marks non-significant rows `PASS=FALSE`; Freyja ignores the PASS
  column and uses ALT_FREQ of every variant row, and upstream runs Freyja on
  every mapped sample without a zero-variant filter, so an all-`PASS=FALSE`
  TSV with usable rows runs normally (the earlier `PASS==TRUE` gate rejected
  such samples and was removed). A header-only/non-numeric TSV or a CSV
  barcode table whose mutation columns overlap no variant row makes real
  Freyja return rc=0 with a spurious 100% lineage call; the rules fail closed
  on both (the CSV overlap check applies to the CSV barcode path; the
  downloaded feather path guards usable rows plus real output shapes). Demix
  output must contain matching non-empty `lineages`/`abundances` rows; boot
  CSVs must have the upstream empty-leading-cell header and numeric quantile
  rows. `freyja_boot`/`_updated` use `--boxplot pdf` and publish upstream
  names `{sample}_lineages.csv`, `{sample}_summarized.csv`,
  `{sample}_lineages.pdf`, `{sample}_summarized.pdf` under
  `variants/freyja/bootstrap/`. The fixture `freyja_barcodes.csv` uses the
  real `usher_barcodes` schema (`REF+POS+ALT` mutation columns) verified
  against Freyja 2.0.1.
- **`consensus_caller=ivar` zero-variant routing (P3-2).** The Illumina
  zero-variant record gate (`SN ... > 0` from the bcftools stats of the
  bcftools consensus path) applies only when `consensus_caller != 'ivar'`;
  under `consensus_caller=ivar`, `pangolin`, `pangolin_run_updated`,
  `nextclade` and `plot_base_density` run on all mapped samples whose
  consensus was produced, matching upstream `workflows/viralrecon.nf:531-542`
  and `subworkflows/local/consensus_ivar/main.nf:27-39`.
- **`save_mpileup` for both callers (P3-4).** When `save_mpileup=true`,
  `save_mpileup_ivar` writes `variants/ivar/{sample}.mpileup` for iVar
  amplicon runs and `save_mpileup_bcftools` writes
  `variants/bcftools/{sample}.orig.mpileup.gz` for bcftools amplicon and
  metagenomic runs. When false, no mpileup output is declared or written (no
  zero-byte placeholder). `call_variants_ivar` streams mpileup through iVar
  without a tee; the bcftools rule produces its `.orig.mpileup.gz` in a
  separate second mpileup pass rather than teeing the first, and upstream's
  `*.mpileup` publish pattern does not match its own `.mpileup.gz` module
  output. These are intentional, tested deviations.
- **Plain-directory Kraken2 databases (P3-5).** `untar_kraken2_db` accepts a
  `.tar.gz` archive (upstream single-prefix strip semantics) or an already
  extracted plain directory, which is validated for the expected database
  layout and symlinked as `reference/kraken2_db`; any other path fails fast
  with an explicit message. Upstream treats non-`.tar.gz` paths as
  directories (`prepare_genome_illumina/main.nf:83-99`).

### Environment pin deviations

All env specs use channel-qualified exact pins. Most tool closures follow the
upstream 3.0.0 module `environment.yml` pins, but the following deliberate
runtime deviations and merged closures exist (this is the fidelity table
referenced by `envs/*.yaml` comments):

| Environment spec | Port pins (relevant deviations) | Upstream 3.0.0 module pin(s) | Reason |
|---|---|---|---|
| `envs/multiqc.yaml` | `multiqc=1.21`, `pyyaml=6.0.2`, `rich=12.6.0` | `multiqc=1.31` (`modules/nf-core/multiqc`) | upstream `multiqc_to_custom_csv.py` reads aggregate yaml names written by 1.21, not 1.31 per-plot yamls; explicit pyyaml/rich pins fix live import/attribute failures |
| `envs/r.yaml` | `r-base=4.3.3`, `r-tidyverse=2.0.0`, `bioconductor-biostrings=2.70.1`, `bioconductor-complexheatmap=2.18.0` | `r-base=4.2.0`, `r-tidyverse=1.3.2`, `biostrings=2.66.0`, `complexheatmap=2.14` (`local/plot_mosdepth_regions`) | R 4.2 build chain repeatedly failed package-mirror downloads; ComplexHeatmap 2.14 is r42-only and pins R < 4.3 |
| `envs/consensus.yaml` | `python=3.10`, `samtools=1.22.1`, `htslib=1.22.1`, `bedtools=2.31.1`, `bcftools=1.22`, `sed=4.9` (merged consensus chain) | `make_bed_mask`: `python=3.9.5`, `samtools=1.14`; `bedtools=2.31.1`; `bcftools=1.22`; rename step `sed=4.9` | Python 3.9.5 zlib constraint conflicts with samtools 1.22.1; Python is only the make_bed_mask helper; merged closure |
| `envs/quast.yaml` | `quast=5.3.0`, `python=3.10` | `quast=5.3.0` | explicit Python 3.10: quast imports `distutils`, and its py312/py313 builds fail at startup |
| `envs/snpeff.yaml` | `snpeff=5.0`, `snpsift=4.3.1t`, `htslib=1.22`, `bcftools=1.22` | local `snpeff=5.0`, `snpsift=4.3.1t`; tabix `htslib=1.21`; stats stage separate `bcftools` | htslib bumped for bcftools 1.22's `>=1.22` constraint; bcftools merged into the env for the stats stage |
| `envs/pangolin.yaml` | `pangolin=4.3.1`, `gofasta=1.2.3`, `pangolin-data=1.32`, `snakemake=7.32.4` | `pangolin` module pins plus added explicit `gofasta=1.2.3` | pangolin <= 4.4 calls `gofasta ... -t`, removed in gofasta 2.0.0 (`-T`), so the explicit 1.2.3 pin avoids resolution to 2.x |
| `envs/coreutils.yaml` | `coreutils=9.5`, `grep=3.11`, `gzip=1.13`, `lbzip2=2.5`, `sed=4.8`, `tar=1.34` | nf-core coreutils modules pin `sed=4.8`; the sed-only local modules pin `sed=4.9` | merged utilities env uses sed 4.8 |
| `envs/bcftools.yaml` | `bcftools=1.22`, `htslib=1.22.1` | `bcftools=1.22` with tabix module `htslib=1.21` | consolidated bcftools closure |
| `envs/variants_long_table.yaml` | `python=3.13.2`, `matplotlib=3.10.1`, `pandas=2.2.3`, `scipy=1.15.2`, `bcftools=1.22`, `htslib=1.22.1`, `snpeff=5.0`, `snpsift=4.3.1t` (+ `r-sys`, `regex`) | separate upstream `local/make_variants_long_table`, bcftools query, snpEff and SnpSift envs | merged closure for the long-table and additional-annotation rules; component versions follow their module envs |

Other merged rules similarly combine several upstream process environments into
one content-addressed conda env (for example `assemblers`, assembly-QC,
samtools and iVar mpileup chains); their main tool versions follow the
upstream module pins listed in the spec comments.

### Resource label fidelity

Unmerged default-path rules use the upstream `withLabel` profiles
(`process_single` 1c/6 GB/4 h, `process_low` 2c/12 GB/4 h,
`process_medium` 6c/36 GB/8 h, `process_high` 12c/72 GB/16 h). The audited
resource alignments and remaining consolidations are:

| Rule(s) | Upstream label / request | Port request | Status |
|---|---|---|---|
| `pycoqc` | `process_medium` (6c/36G/8h) | 6c/36G/8h | aligned |
| `artic_guppyplex` | `process_high` (12c/72G/16h) | 12c/72G/16h | aligned |
| `kraken2_nanopore` | `process_high` (12c/72G/16h) | 12c/72G/16h | aligned |
| `freyja_boot`, `freyja_boot_updated` | `process_high` (12c/72G/16h) | 12c/72G/16h | aligned |
| `freyja_demix`, `freyja_demix_updated` | `process_low` (2c/12G/4h) | 2c/12G/4h | aligned |
| `plot_mosdepth_genome`, `plot_mosdepth_amplicon` | `process_medium` (6c/36G/8h) | 6c/36G/8h | aligned |
| `filter_bam_samtools_nanopore` | consolidated `SAMTOOLS_VIEW`/`SAMTOOLS_INDEX` `process_low` (2c/12G/4h) + `BAM_STATS_SAMTOOLS` `process_single` (1c/6G/4h) | 6c/36G/8h | deliberate consolidation: one rule runs view/index/stats; aggregate request exceeds each subtask |
| other merged rules | multiple upstream process labels | one combined request (typically the maximum component label) | structural consolidation; not a 1:1 `withLabel` mapping |

### Unported upstream parameters and input modes

The port has 76 `[config]` keys (upstream 3.0.0 `nextflow_schema.json` has 104
params); the following upstream non-housekeeping parameters and input modes
are intentionally not ported:

| Upstream feature | Upstream reference | Port behavior |
|---|---|---|
| `primer_fasta` (custom primer FASTA) | `subworkflows/local/prepare_genome_illumina/main.nf:131-141` | not ported; primer FASTA is derived from the configured BED |
| `bowtie2_index` (prebuilt index) | `subworkflows/local/prepare_genome_illumina/main.nf:147-176` | not ported; `build_bowtie2_index` builds from the configured FASTA |
| `blast_db` (prebuilt BLAST database) | `subworkflows/local/prepare_genome_illumina/main.nf:191-214` | not ported; `make_blast_db` builds from the staged assembly/reference inputs |
| `artic_scheme`, `primer_set` | upstream nanopore/ARTIC parameters | not ported as separate toggles; `primer_set_version` selects the guppyplex length window and `primer_bed` supplies the BED |
| `save_reference` | upstream publish-only flag | documented no-op (reference files stay under `reference/`) |
| `skip_multiqc` | upstream MultiQC skip flag | not ported as a gate; MultiQC runs on its platform branch |
| `save_unaligned` | upstream bowtie2 `--un-gz`/`--un-conc-gz` publish flag | documented no-op; `save_unaligned` and `save_reference` are not ported as gates |
| flat unsheeted nanopore FASTQ directory | `workflows/viralrecon.nf:734-746` | not ported; nanopore requires `<fastq_dir>/<barcode>/reads.fastq.gz` plus metadata sample→barcode rows |
| single-end Illumina rows | `assets/schema_input.json` (`fastq_2` optional); `modules/nf-core/spades/main.nf` `meta.single_end` | not ported; Illumina requires paired `<sample>_R1/_R2.fastq.gz` |
| multi-run `CAT_FASTQ` concatenation | upstream `cat_fastq` per-run channel | not ported; one R1/R2 pair per sample is expected |
| optional GFF (`ch_gff = Channel.empty()`) | `subworkflows/local/prepare_genome_illumina/main.nf:55-67` | `config.gff` is required for the default build (`build_snpeff_db` requires a readable GFF/GTF); GFF/GTF support is implemented as above |
| commercial ONT basecalling (`guppy_basecaller`/`guppy_barcoder`) | upstream GUPPYBASECALLER | structural exclusion: reads must be basecalled before the workflow |

### Published-output, path and sentinel deviations

The Illumina mosdepth rules, Freyja boot names/PDFs, PycoQC HTML+JSON and
`save_mpileup` outputs were aligned to upstream naming as noted above.
Remaining differences are listed honestly here (no undeclared temporary files
are left behind: scratch is per-run and cleaned on exit):

| Rule/output | Upstream 3.0.0 | Port | Status |
|---|---|---|---|
| `pycoqc` | publishes `*.html` + `*.json` | `pycoqc/pycoqc.html` + `pycoqc/pycoqc.json` (flags `--summary_file`/`--html_outfile`/`--json_outfile`) | aligned |
| `nanoplot` | publishes HTML/PNG/NanoStats/log outputs under `nanoplot/{sample}` | declares/publishes only `nanoplot/{sample}/NanoStats.txt`; other upstream outputs are produced in scratch and discarded | omitted |
| `picard_metrics`, `picard_metrics_wgs` | 5 metrics + 5 PDFs under `variants/bowtie2/picard_metrics/pdf` | 5 metrics files under `variants/bowtie2/picard_metrics/`; PDFs not published | omitted |
| `assemble_spades` | optional `scaffolds.fa.gz`, `contigs.fa.gz`, `transcripts.fa.gz`, `gene_clusters.fa.gz`, `assembly.gfa.gz`, `warnings.log`, `spades.log` | 4 declared outputs (`scaffolds.fa.gz`, `contigs.fa.gz`, `assembly.gfa.gz`, `spades.log`); optional transcripts/gene-clusters/warnings omitted; placeholder scaffolds/contigs/gfa may stand in where upstream drops an empty assembly | partial/omitted |
| `artic_minion` | publishes `*.{sorted.bam,sorted.bam.bai,fail.vcf,merged.vcf,primers.vcf,gz,tbi,consensus.fasta}` under `artic_minion/` | 7 declared files: sorted/primertrimmed BAM+BAI, `pass.vcf.gz`+`.tbi` under `variants/artic_minion/`, consensus renamed to `variants/ivar/consensus/bcftools/{sample}.consensus.fa` to feed shared QUAST/Pangolin/Nextclade rules; merged/primers VCFs omitted | renamed/omitted |
| nanopore VCF/BAM/mosdepth | upstream `artic_minion/` paths and `artic_minion/mosdepth/{genome,amplicon}` | BAM/VCF/stats under `variants/artic_minion/` or `variants/bcftools_stats/`; mosdepth under `variants/mosdepth/` with `{sample}.reference.*` / `{sample}.amplicon.*` names | documented path deviation |
| `freyja_update` | publishes under `variants/freyja/` | writes `usher_barcodes.feather`, `lineages.yml`, `curated_lineages.json` under `freyja_db_name` (default `reference/freyja_db`) and discards upstream extra files | documented path deviation |
| `freyja_boot`/`_updated` | `{sample}_lineages.csv`, `{sample}_summarized.csv`, boxplot PDFs | same underscore names plus `_lineages.pdf`, `_summarized.pdf`; `--boxplot pdf` | aligned |
| Illumina `mosdepth`/`plot_mosdepth` | `${meta.id}` prefix; summary published; plot publishes per-sample + all_samples coverage TSV/PDF and heatmap when R produces one | upstream names under internal `variants/bowtie2/mosdepth/_work/{genome,amplicon}`; plot publishes `variants/bowtie2/mosdepth/{genome,amplicon}` with per-sample coverage TSV/PDF, `all_samples.mosdepth.coverage.tsv`, heatmap only when R writes one; empty dir when no samples | aligned names/added internal `_work` directory |
| `multiqc_nanopore` | emits `fail_mapped_samples_nanopore_mqc.tsv` and has no `custom_data` entry for it in upstream config | emits `fail_mapped_reads_mqc.tsv` and `fail_mapped_samples_mqc.tsv`; `scripts/multiqc_config_nanopore.yml` has no custom_data entry for them either (documented; `fail_mapped_reads_mqc.tsv`/`fail_mapped_samples_mqc.tsv` files follow the Illumina names) | deviation |

Sentinel/placeholder behavior for upstream-dropped empty channels is kept
only where a declared file is required for DAG/contract stability and is
documented/tested:

- **Removed during this remediation:** Illumina `plot_mosdepth_*` sentinel
  `sample\tnote` TSV/comment-only `%PDF-1.4` PDFs and `NO_INPUTS.txt` (empty
  output directory instead); `barcode_qc_manifest`'s placeholder
  `fail_guppyplex_count` header (now computed by `guppyplex_qc`);
  `call_variants_ivar`'s zero-byte `.mpileup` placeholder (only
  `save_mpileup_ivar` declares/writes it when enabled); Freyja header-only
  success files (fail closed instead).
- **Nanopore plot rules:** when no selected input passes its gates,
  `plot_mosdepth_genome_nanopore` writes `NO_INPUTS.txt` in its output
  directory, and the heatmap/matrix contract files are clearly marked
  non-data sentinels (`sample\tnote` TSV, comment-only `%PDF-1.4` PDF, or a
  header-only `sample` amplicon MultiQC TSV); MultiQC reads only its explicit
  named inputs (never `NO_INPUTS.txt`, `*.heatmap.tsv` or `*.heatmap.pdf`),
  and tests assert these sentinel contents, selection/gate filtering, and
  that MultiQC's explicit input patterns never select `NO_INPUTS.txt` or the
  heatmap sentinel files.
- **Other retained placeholders:** `quast_consensus` zero-input writes
  header-only `Assembly` `report.tsv`/`quast.consensus.tsv`;
  `variants_long_table`, `variants_long_table_bcftools` and
  `additional_annotation` write a header-only `SAMPLE` CSV only when a
  verified zero-row query leaves no data; `assemble_spades` may write
  placeholder scaffolds/contigs/assembly when upstream would drop the empty
  assembly. Downstream consumers treat header-only tables as having no data
  rows, and static/executed tests cover these zero-input branches.

### Local correctness and portability fixes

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
  Illumina branch unless `consensus_caller=ivar` (see above); the nanopore
  branch uses its reads/mapped gates instead. Dead inner `(config.platform ==
  'nanopore' || ...)` alternatives were removed from `consensus_filter`,
  `consensus_filter_bcftools`, `consensus_call` and `consensus_call_wgs`,
  whose outer `platform != 'nanopore'` made them unreachable.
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
  callers.
- **3' adapters / primer handling** — `threeprime_adapters=true` uses cutadapt
  `-a/-A` instead of `-g/-G`; `skip_noninternal_primers=true` passes
  `reference/primers.fa` through unchanged.
- **Publish-only flags** — `save_unaligned` and `save_reference` are not
  ported as gates: `save_unaligned` is a documented no-op (intermediates are
  kept as declared outputs) and reference files remain under `reference/`
  (FastQC/MultiQC outputs follow `out_dir`).
- **Gated phase-3 shells and portability** — pycoQC uses
  `--summary_file`/`--html_outfile`/`--json_outfile`, NanoPlot uses
  `--fastq`/`--outdir`/`--threads`, unassigned barcodes are reported at
  `>= min_barcode_reads`, `cat_fastq` requires each FASTQ's line count to be
  divisible by 4 (a line-count block check, not full `@`/`+` record-structure
  validation) while accepting a valid zero-record gzip, `fastp` accepts its
  legitimate 0-byte outputs when no reads are written (validating gzip
  whenever non-empty), `snpeff_ann` accepts the upstream HTML-fragment summary
  (no `<html>` wrapper), and absolute input paths such as
  `--arg raw_dir=/data/project/reads` are preserved rather than prefixed with
  the working directory. That absolute path sweep covers the 24 phase-3
  rules, and all 18 assembly/QC/plot/Nextclade rules resolve or space-safely
  expand their placeholder paths explicitly; every declared output is guarded
  against input deletion and cleared before any input content is read. No
  rule prefixes placeholder paths with `$wd/` or `$PWD/` (a static guard
  forbids bare, quoted, and braced forms such as `$wd/{...}`, `"$wd"/{...}`,
  and `${wd}/{...}`). `freyja_update` publishes only its three declared
  database outputs, discarding upstream extra files with the per-run scratch
  directory.
- **Gated-rule hardening** — the 12 phase-1 gated rules (`consensus_call`,
  `consensus_call_wgs`, `consensus_filter`, `consensus_filter_bcftools`,
  `consensus_ivar`, `consensus_ivar_wgs`, `snpeff_ann`, `snpsift_extract`,
  `pangolin`, `pangolin_run_updated`, `nextclade`, `plot_base_density`) use
  strict `set -euo pipefail`, a resolved-path `assert_not_input` guard for
  every output before any clear, guarded `rm -f --` stale-output clearing,
  per-rule private `mktemp -d` scratch under `${TMPDIR:-/tmp}` with an `EXIT`
  trap, fail-closed input (`-s`, `gzip -t`, FASTA header, database dir) and
  output validation, and `mv --` publish. `barcode_qc_manifest`'s `fastq_dir`
  pattern is `barcode*/*.fastq.gz` so engines that require at least one
  directory match accept the nested barcode layout. `untar_kraken2_db` is
  POSIX portable: it omits GNU-only `tar -a` (both GNU and BSD tar auto-detect
  compression on read) and counts top-level archive prefixes with `sed`/`awk`
  instead of GNU `grep -o -P`, preserving upstream `--strip-components 1`
  semantics for single-prefix tarballs.

## Branch coverage and live-run scope

`test/branch_coverage_inventory.json` is the machine-readable inventory of
all 115 rules: exact `when` expressions, config/runtime gate atoms,
live-default classification, executed-test modules, engine scenarios and
hardened-rule evidence. `test/test_branch_coverage_inventory.py` parses
`main.oxoflow` and fails when any rule, gate, config default, default-plan
classification, runtime-skip reason or cited test evidence drifts. Every rule
is executed by at least one production-shell test module with deterministic
stubs/fixtures (no rule is unreferenced/unexecuted).

### What the default live run executes

- Under shipped defaults the current 115-rule plan (`oxo-flow dry-run
  main.oxoflow --samples first:1`) is `Plan: would run: 53 | skip: 62 |
  completed: 0 (DAG size: 115)`. Those 53 planned rules comprise 46 distinct
  executed rules (two samples each unless a rule is per-sample/aggregate) and
  the same 7 runtime-skipped rules (2 samples each = 14 skipped attempts, all
  `condition evaluated to false`). The other 62 rules are statically gated
  off by the default config (nanopore-only, metagenomic-only, alternate
  callers/consensus/assemblers, database update/build branches, opt-in flags
  such as MarkDuplicates, plasmidID, host-filtered alignment, pycoQC,
  additional annotation, gunzip, and the routing/staging rules whose alternate
  branch is off); each is enabled in a truth-table config scenario and would
  need a matching profile and staged inputs to run live.
- **Historical host observation:** the last recorded full host live run was
  at base commit `11ee5ee8` (before this audit remediation, 104-rule head):
  48 planned rules = 41 distinct executed (66 successful invocations
  including per-sample instances) + 7 runtime-skipped (14 skipped attempts),
  56 statically gated, 0 failed, exit code 0. The current 115-rule head has
  been verified by engine `validate`/`lint`/dry-run plans, executed engine
  scenario groups and the full offline shell-test suite; **no new host live
  run has been performed for this head**, and no new host live-green claim is
  made here.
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
  `min_mapped_reads` (or select `consensus_caller=ivar`, where the zero-variant
  gate no longer blocks Pangolin/Nextclade/base-density; for the nanopore
  branch, reads above `min_guppyplex_reads` plus staged Nextclade/Pangolin
  reference directories are also required; the host profile's staged
  Nextclade/Pangolin reference data are unused on Illumina because these
  rules are runtime-gated off).
- **Default config/profile check:** the historical host live config snapshot
  is `platform=illumina`, `protocol=amplicon`, skip flags false and
  `fastq_dir=test/fixtures/raw_nanopore`. This is a host profile choice, not
  a repo default defect: `fastq_dir` is read only on the nanopore branch
  (`barcode_qc_manifest`, `barcode_read_count`, `guppyplex_qc` and nanopore
  FASTQ globs), while the Illumina default consumes `raw_dir=test/fixtures/raw`
  and matches the shipped Illumina fixtures. Upstream leaves
  platform/protocol/fastq_dir unset; the port's documented
  `illumina`/`amplicon` defaults are intentional. The host profile's
  `fastq_dir` override is inert on Illumina; repo defaults and host profile
  arguments were not changed.

### Gated branches exercised by executed stub/fixture tests

- **Audit-remediation branch tests:** `test/test_audit_p1_remediation.py`
  executes the production shells for custom-reference staging (GFF and GTF
  with non-fixture names, fail-closed inputs, stale clearing, mutation back
  to the fixture path), both pre-MarkDuplicates/analysis BAM routing branches
  (trimmed/untrimmed and MarkDuplicates/plain, with mutation tests reverting
  consumer inputs), the nanopore barcode count reader and `guppyplex_qc`
  threshold table (exact counts, below/at/above `min_barcode_reads` and
  `min_guppyplex_reads`, mutation of the comparator), `build_snpeff_db` GFF3
  vs GTF dispatch and custom basename DB name (stub rejects a wrong format
  flag; mutation test), `save_mpileup_ivar`/`save_mpileup_bcftools` true/false
  paths and failure clearing, and plain-directory Kraken2 DB validation.
  `test/check_engine_runs.py` adds `scenario_audit_p1_staging_and_barcode_gate`
  (custom non-fixture FASTA/GFF/BED staged and consumed with numeric sizes and
  primer FASTA assertions; barcode counts 50/100 skipped and 101 run),
  `scenario_illumina_plot_outputs` (Illumina mosdepth upstream names and plot
  outputs, no sentinels), Freyja empty/non-numeric/no-barcode-overlap
  fail-closed and all-`PASS=FALSE` run cases, and the
  `consensus_caller=ivar` zero-variant downstream routing case.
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
  stubs (20 scenario groups). `scenario_gated_variant_consensus_family`
  exercises variant-record `> 0` true/false (including zero-variant skips for
  all rules with that atom and the `consensus_caller=ivar` bypass), mapped-read
  `> min_mapped_reads` equality/true/false, and nanopore
  `reads_count > min_guppyplex_reads` true/false. The
  `scenario_fastp_empty_reads_gate` exercises `reads_count('fastp/...') > 0`
  both ways for `kraken2`, `align_bowtie2`, `align_bowtie2_hostfiltered`,
  `assembly_fastq` and `assembly_kraken2_reads` (zero-record valid gzip
  fastp outputs skip; one-read outputs run). Existing scenarios cover Freyja
  mapped/read gates and Freyja fail-closed/all-`PASS=FALSE` behavior,
  Mosdepth/plot filters and Illumina outputs, nanopore outputs and
  reference/assembly gates.
- **Static gate truth table:** `test/test_branch_truth_table.py` evaluates all
  real `when` expressions (runtime atoms deferred) against an independent
  intended-gating model over 56 config scenarios; every gated rule is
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
  assemblers), including custom/non-fixture reference staging, gzip source
  references, `skip_ivar_trim` reachability, MarkDuplicates routing
  (`skip_markduplicates=false`), `save_mpileup` for both callers and nanopore
  barcode-gate plans in `test/check_plans.sh`.
- Offline executed rule-shell tests (`test/test_rule_*.py`, `test_harness.py`
  and the regression modules) that extract the real shells from
  `main.oxoflow`, stub external tools, and assert outputs, numeric long-table
  values, failure injection, stale-output cleanup and rerun behaviour
  (including stale per-sample files in variant/Pangolin directories).
  `test/test_audit_p1_remediation.py` covers the audit-remediation branches
  and mutations described above.
- Real-engine minimal execution tests (`test/check_engine_runs.py`) over
  selected production rules with boundary stubs, including the 20 scenario
  groups for gated variant/consensus/annotation/plot/freyja families,
  empty-fastp reads gate and the audit staging/barcode/plot scenarios, plus
  numeric script tests (`test/test_scripts.py`) and static/env-pin checks.
- Branch-coverage inventory drift tests
  (`test/test_branch_coverage_inventory.py` against
  `test/branch_coverage_inventory.json`) and the 56-scenario static gate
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
