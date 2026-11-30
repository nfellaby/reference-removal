# reference-removal

A Nextflow (DSL2) pipeline that removes reads derived from one or more **reference sequences** (spike-ins, internal controls, host) from metagenomic FASTQ data, and reports how much was removed and whether any reference signal is left.

> **Status: in development on `refactor/nf-core`.** This is the nf-core-based redesign of v2. The code passes `nextflow lint` and `-stub-run` tests, but it has **not yet been run on real data**. See [Status and known gaps](#status-and-known-gaps).

## Contents

- [Overview](#overview)
- [Pipeline steps](#pipeline-steps)
- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Input: samplesheet](#input-samplesheet)
- [Input: reference(s)](#input-references)
- [Parameters](#parameters)
- [Usage examples](#usage-examples)
- [Outputs](#outputs)
- [The removal summary table](#the-removal-summary-table)
- [Profiles and configuration](#profiles-and-configuration)
- [Testing](#testing)
- [Repository layout](#repository-layout)
- [nf-core components](#nf-core-components)
- [Status and known gaps](#status-and-known-gaps)
- [Changes from v2](#changes-from-v2)

## Overview

```
samplesheet ──> 1. QC ──────────> 2. Deacon ─────────> 3. Alignment ──────────> clean reads ──> 4. Kraken2 (optional)
                fastp             minimizer depletion   minimap2 + samtools                      PlusPF + KrakenTools
                (Scylla settings) vs reference index    keep unmapped reads                      flag residual reference
                                        ▲                      ▲
                     reference FASTA(s) ┴── combined once ─────┘

every sample ──> seqkit stats (raw + clean) + Deacon JSON + Kraken2 report ──> summary/removal_summary.tsv, MultiQC
```

The two removal stages are complementary:

- **Deacon** matches minimizers, so it is fast and removes near-identical reference reads, but can miss divergent ones.
- **Alignment** (minimap2) catches reference reads that share too few minimizers for Deacon to call them.

The optional **Kraken2** step is an independent check on the final reads: any read still classified as one of the reference taxa (`--reference_taxids`) is pulled out and counted, so residual reference signal is flagged per sample.

Each sample is routed by the `platform` column of the samplesheet, so single-end Illumina and long reads are handled correctly in the same run.

## Pipeline steps

| # | Step | Tool (nf-core module) | Illumina (SE or PE) | ONT / PacBio |
|---|---|---|---|---|
| 0 | Reference prep | `find/concatenate`, `deacon/index` | Concatenate all reference FASTAs into one; build a Deacon index once | same |
| 0 | Raw read counts | `seqkit/stats` | per sample | per sample |
| 1 | QC | `fastp` | fastp defaults + `--low_complexity_filter` | `--disable_adapter_trimming --low_complexity_filter --qualified_quality_phred 10` |
| 2 | Deacon depletion | `deacon/filter` | deplete mode, `--abs-threshold 2 --rel-threshold 0.01` | same |
| 2b | Deacon removed reads (optional) | local `DEACON_SEARCH` | search mode, keeps what Deacon removed | same |
| 3 | Alignment | `minimap2/align` | `-x sr`, mates aligned as pairs | `-x map-ont` (ONT) or `-x map-hifi` (PacBio) |
| 3 | Keep unmapped | `samtools/fastq` | `-f 12 -F 2304`: only pairs where **both** mates are unmapped | `-f 4 -F 2304` |
| 3b | Aligned removed reads (optional) | `samtools/fastq` | `-G 12 -F 2304` | `-F 2308` |
| 0 | Clean read counts | `seqkit/stats` | per sample | per sample |
| 4 | Kraken2 screen (optional) | `kraken2/kraken2`, `krakentools/extractkrakenreads`, `untar` | PlusPF; extract reads assigned to `--reference_taxids` (children included) | same |
| – | Summary | local `READ_ACCOUNTING` | one TSV row per sample, combined into `removal_summary.tsv` | same |
| – | Report | `multiqc` | fastp and Kraken2 results | same |

Notes on the choices:

- **QC matches mSCAPE/Scylla.** The fastp arguments are taken from [artic-network/scylla](https://github.com/artic-network/scylla) `modules/preprocess.nf` (commit `45741e1`). Both argument strings are parameters, so they can be changed per run.
- **Paired-end rule.** A pair is removed if *either* mate is assigned to the reference, both in Deacon (its default) and in the alignment step.
- **One aligner.** minimap2 is used for every platform; the preset is chosen from `platform`. Its BAM output is name-sorted (`samtools sort -n`) so `samtools fastq` keeps mates together.
- **Secondary and supplementary alignments** are never written to FASTQ (`-F 2304`).

## Requirements

- [Nextflow](https://www.nextflow.io/) **25.04.0 or later** (`manifest.nextflowVersion = '!>=25.04.0'`).
- The [nf-schema](https://github.com/nextflow-io/nf-schema) plugin **3.0.0** (downloaded automatically by Nextflow on first run).
- One of Docker, Singularity/Apptainer, or Conda/Mamba. Every process pins its own container or Conda environment.
- [nf-core/tools](https://nf-co.re/docs/nf-core-tools) 3.3 or later, only to install the nf-core modules (see [Installation](#installation)).
- For step 4: a Kraken2 database, normally [PlusPF](https://benlangmead.github.io/aws-indexes/k2) (directory or `.tar.gz`). PlusPF is roughly 77 GB and Kraken2 loads it into memory. `KRAKEN2_KRAKEN2` requests 48 GB by default (`conf/base.config`), so raise it for the full PlusPF or add `--memory-mapping` via `ext.args`.

Default resources come from `conf/base.config`, capped at 4 CPUs, 10 GB and 240 h by `process.resourceLimits`. Raise the caps for real data (see [Profiles and configuration](#profiles-and-configuration)).

## Installation

Install the nf-core modules once, from the pipeline root, then commit `modules/nf-core/`, `subworkflows/nf-core/` and `modules.json` so the pipeline runs straight from GitHub:

```bash
# nf-core/tools 3.x needs Python 3.9 or later, so give it its own environment
micromamba create -n nf-core -c conda-forge -c bioconda python=3.12 "nf-core>=3.3"
micromamba activate nf-core
bash install_nfcore_components.sh
```

Do not install nf-core into an environment with an older Python (for example 3.6): conda then resolves an old nf-core/tools release that crashes on start-up with `TypeError: Can't instantiate abstract class NullFile`. The script checks for this and stops with a hint.

The script installs these into `modules/nf-core/` and `subworkflows/nf-core/`:

```
modules:      fastp  deacon/index  deacon/filter  minimap2/align  samtools/fastq
              kraken2/kraken2  krakentools/extractkrakenreads
              untar  find/concatenate  seqkit/stats  multiqc
subworkflow:  utils_nfschema_plugin
```

`bin/summarise_removal.py` must be executable (`chmod +x bin/summarise_removal.py`); Nextflow adds `bin/` to each task's `PATH`.

## Quick start

```bash
nextflow run main.nf -profile docker \
    --input      samplesheet.csv \
    --reference  reference.fasta \
    --outdir     results
```

With the optional Kraken2 screen:

```bash
nextflow run main.nf -profile docker \
    --input            samplesheet.csv \
    --reference        'refs/*.fasta' \
    --run_kraken2 \
    --kraken2_db       /db/k2_pluspf.tar.gz \
    --reference_taxids '12242 10710' \
    --outdir           results
```

Print the full parameter help with `nextflow run main.nf --help`.

## Input: samplesheet

A CSV with a header row and **named** columns, validated against `assets/schema_input.json`:

| Column | Required | Description |
|---|---|---|
| `sample` | yes | Sample ID. No spaces; must be unique in the sheet. |
| `platform` | yes | `illumina`, `ont` or `pacbio`. Decides the QC settings and the minimap2 preset. |
| `fastq_1` | yes | Path to read 1 (or the only read file). Must exist and end in `.fastq.gz` or `.fq.gz`. |
| `fastq_2` | no | Path to read 2 for paired-end Illumina. Leave empty for single-end. Not allowed for `ont`/`pacbio`. |

Example (`assets/samplesheet.csv`):

```csv
sample,platform,fastq_1,fastq_2
stool_01,illumina,/data/run1/stool_01_R1.fastq.gz,/data/run1/stool_01_R2.fastq.gz
swab_02,illumina,/data/run1/swab_02.fastq.gz,
csf_03,ont,/data/run2/csf_03.fastq.gz,
```

Rules the pipeline enforces:

- Single-end and paired-end samples, and short and long reads, can be mixed in one sheet.
- A sample is single-end when `fastq_2` is empty.
- Duplicate sample IDs stop the run. To combine several lanes, concatenate them per sample before the run (multi-lane merging is not built in).

## Input: reference(s)

`--reference` takes:

- one FASTA: `--reference tmv.fasta`
- a comma-separated list: `--reference tmv.fasta,lambda.fasta`
- a quoted glob: `--reference 'refs/*.fasta'`

When there is more than one FASTA they are concatenated (sorted by file name) into a single reference named by `--reference_name` (default `reference`), so Deacon and minimap2 always see exactly the same sequences.

Prebuilt indexes skip the matching build:

- `--deacon_index ref.idx` skips `DEACON_INDEX`. It must be built with the same Deacon version as `deacon/filter` (0.15.0 in the current nf-core module).
- `--minimap2_index ref.mmi` is used in place of the FASTA. A `.mmi` is tied to the preset it was built with, so only use it when **every sample in the run** uses that preset (for example, an ONT-only run with a `map-ont` index). Otherwise leave it unset and minimap2 indexes the FASTA on the fly, which is fast for spike-in-sized references.

With no `--reference`, you must give `--deacon_index`, plus `--minimap2_index` unless `--skip_alignment` is set.

## Parameters

All parameters are defined in `nextflow.config` and validated against `nextflow_schema.json`.

### Input and output

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV (see above). |
| `--outdir` | required | Output directory. |
| `--publish_dir_mode` | `copy` | How results are published: `symlink`, `rellink`, `link`, `copy`, `copyNoFollow` or `move`. |

### Reference

| Parameter | Default | Description |
|---|---|---|
| `--reference` | `null` | Reference FASTA(s): path, comma-separated list or quoted glob. |
| `--reference_name` | `reference` | Name for the combined reference and its indexes. |
| `--deacon_index` | `null` | Prebuilt Deacon index (`.idx`). |
| `--minimap2_index` | `null` | Prebuilt minimap2 index (`.mmi`); see the preset caveat above. |

### Step 1: QC (fastp)

| Parameter | Default | Description |
|---|---|---|
| `--skip_qc` | `false` | Skip QC; raw reads go straight to Deacon. |
| `--fastp_short_args` | `--low_complexity_filter` | fastp arguments for Illumina reads (Scylla default). |
| `--fastp_long_args` | `--disable_adapter_trimming --low_complexity_filter --qualified_quality_phred 10` | fastp arguments for ONT and PacBio reads (Scylla default). |
| `--adapter_fasta` | `null` | Custom adapter FASTA for Illumina reads. |
| `--save_qc_failed_reads` | `false` | Publish reads that fail fastp filters to `qc/fastp/`. |

### Step 2: Deacon

| Parameter | Default | Description |
|---|---|---|
| `--deacon_kmer` | `31` | k-mer length used to build the index. |
| `--deacon_window` | `15` | Minimizer window used to build the index. |
| `--deacon_abs_threshold` | `2` | Minimum number of minimizer hits to call a read reference. |
| `--deacon_rel_threshold` | `0.01` | Minimum fraction of a read's minimizers that must hit. |

### Step 3: Alignment

| Parameter | Default | Description |
|---|---|---|
| `--skip_alignment` | `false` | Skip alignment; Deacon output is the final output. |
| `--minimap2_args` | `null` | Extra minimap2 arguments for every platform (the preset is set automatically). |
| `--pacbio_preset` | `map-hifi` | minimap2 preset for PacBio reads: `map-hifi` or `map-pb` (CLR). |
| `--save_removed_reads` | `false` | Publish the reads removed by Deacon and by alignment to `removed_reads/`. |

### Step 4: Kraken2 (optional)

| Parameter | Default | Description |
|---|---|---|
| `--run_kraken2` | `false` | Run Kraken2 on the final clean reads. |
| `--kraken2_db` | `null` | Kraken2 database directory or `.tar.gz` (normally PlusPF). Required with `--run_kraken2`. |
| `--kraken2_confidence` | `0.0` | Kraken2 `--confidence` (0 to 1). |
| `--reference_taxids` | `null` | NCBI taxids of the reference organism(s), space or comma separated, e.g. `'12242 10710'` (TMV, lambda). Children are included. Without it, Kraken2 runs but no reads are flagged. |
| `--residual_reference_threshold` | `0.0` | A sample is flagged when reference-assigned fragments / all Kraken2 fragments is above this. `0.0` flags any residual reference read. |

### Reporting and generic

| Parameter | Default | Description |
|---|---|---|
| `--skip_multiqc` | `false` | Skip MultiQC. |
| `--help` | `false` | Print parameter help and exit. |
| `--validate_params` | `true` | Validate parameters against the schema. |

Advanced: per-tool arguments can also be changed through `ext.args` in a custom config (see `conf/modules.config`).

## Usage examples

**Deacon only (no alignment), several spike-in references:**

```bash
nextflow run main.nf -profile singularity \
    --input samplesheet.csv \
    --reference tmv.fasta,lambda.fasta,phix.fasta --reference_name spikeins \
    --skip_alignment \
    --outdir results_deacon_only
```

**Keep a record of everything removed:**

```bash
nextflow run main.nf -profile docker \
    --input samplesheet.csv --reference tmv.fasta \
    --save_removed_reads --save_qc_failed_reads \
    --outdir results
```

**Reuse prebuilt indexes for an ONT-only run against a large host reference:**

```bash
nextflow run main.nf -profile docker \
    --input ont_samples.csv \
    --deacon_index host.idx --minimap2_index host.map-ont.mmi \
    --outdir results
```

**Stricter Deacon calling and a Kraken2 flag threshold of 0.1%:**

```bash
nextflow run main.nf -profile docker \
    --input samplesheet.csv --reference tmv.fasta \
    --deacon_abs_threshold 3 --deacon_rel_threshold 0.05 \
    --run_kraken2 --kraken2_db /db/k2_pluspf --reference_taxids 12242 \
    --residual_reference_threshold 0.001 \
    --outdir results
```

**On a SLURM cluster with larger resource caps:**

```bash
cat > hpc.config <<'EOF'
process {
    resourceLimits = [ cpus: 32, memory: 256.GB, time: 48.h ]
    queue          = 'standard'
}
EOF
nextflow run main.nf -profile singularity,slurm -c hpc.config \
    --input samplesheet.csv --reference tmv.fasta --outdir results -resume
```

## Outputs

```
<outdir>/
├── clean_reads/<sample>/            final reads, reference removed
│   ├── <sample>.clean_1.fastq.gz        paired-end R1
│   ├── <sample>.clean_2.fastq.gz        paired-end R2
│   └── <sample>.clean_other.fastq.gz    single-end and long reads
├── summary/
│   └── removal_summary.tsv          one row per sample (see below)
├── qc/
│   ├── fastp/                       <sample>.fastp.{html,json,log}  (+ *.fail.fastq.gz with --save_qc_failed_reads)
│   └── stats/                       <sample>.raw.tsv, <sample>.clean.tsv  (seqkit stats)
├── deacon/                          <sample>.deacon.json  (Deacon summary per sample)
├── reference/                       Deacon index built from --reference
├── removed_reads/<sample>/          only with --save_removed_reads
│   ├── <sample>.deacon_removed*.fq.gz           removed by Deacon
│   └── <sample>.aligned_removed_*.fastq.gz      removed by alignment
├── kraken2/<sample>/                only with --run_kraken2
│   ├── <sample>.kraken2.report.txt
│   └── <sample>.reference_taxa.extracted_kraken2_read*.fastq.gz   reads still assigned to --reference_taxids
├── multiqc/                         multiqc_report.html (fastp, Kraken2)
└── pipeline_info/                   execution report, timeline, trace and DAG
```

Single-end clean reads end in `_other.fastq.gz` because `samtools fastq` writes reads without a read-1/read-2 flag to that stream.

## The removal summary table

`summary/removal_summary.tsv` has one row per sample, sorted by sample ID:

| Column | Meaning |
|---|---|
| `sample`, `platform`, `layout` | From the samplesheet; `layout` is `single` or `paired`. |
| `reads_raw` | Reads in the input FASTQ(s). Paired samples count both mates. |
| `reads_after_qc` | Reads entering Deacon (Deacon's `seqs_in`). |
| `removed_qc` | `reads_raw − reads_after_qc`. |
| `removed_deacon` | Reads Deacon removed (`seqs_removed`). |
| `removed_alignment` | Deacon output minus clean reads. |
| `reads_clean` | Reads in the final clean FASTQ(s). |
| `pct_retained` | `100 × reads_clean / reads_raw`. |
| `kraken2_fragments` | All fragments Kraken2 saw, classified or not (a pair counts once). With `--run_kraken2` only. |
| `kraken2_reference_fragments` | Fragments assigned to `--reference_taxids`, children included. |
| `kraken2_reference_fraction` | `kraken2_reference_fragments / kraken2_fragments`. |
| `kraken2_reference_taxa` | Which reference taxa were hit, as `name(taxid):count`. |
| `residual_reference_flag` | `FLAG` if the fraction is above `--residual_reference_threshold`, else `ok`. |

Missing values are written as `NA`.

## Profiles and configuration

| Profile | Effect |
|---|---|
| `docker` | Run in Docker containers (runs as the current user). |
| `arm` | Add to `docker` on Apple Silicon (`--platform=linux/amd64`). |
| `singularity`, `apptainer` | Run in Singularity / Apptainer images. |
| `conda`, `mamba` | Use per-process Conda environments. |
| `slurm` | Submit jobs to SLURM. |
| `test` | Tiny bundled dataset (see [Testing](#testing)). |
| `debug` | Keep work directories and print the host name per task. |

Resources use the standard nf-core labels (`process_single`, `process_low`, `process_medium`, `process_high`) in `conf/base.config`. Failed tasks with exit codes 104, 130 to 145 or 175 are retried once with more resources. Override caps or individual processes in a custom config passed with `-c`:

```groovy
process {
    resourceLimits = [ cpus: 16, memory: 128.GB, time: 24.h ]
    withName: 'MINIMAP2_ALIGN' { cpus = 16 }
    withName: 'KRAKEN2_KRAKEN2' { memory = 120.GB }
}
```

## Testing

`conf/test.config` runs three tiny samples from `tests/data/` (paired-end Illumina, single-end Illumina, ONT) against `tests/data/tiny_ref.fasta`, with `--save_removed_reads`. Run it from the pipeline root, since the test samplesheet uses relative paths:

```bash
# wiring only, no tools needed
nextflow run main.nf -profile test -stub-run

# real tools
nextflow run main.nf -profile test,docker
```

What has been checked so far (Nextflow 25.10.2):

- `nextflow lint` reports no errors.
- `-stub-run` completes for the test profile, for `--run_kraken2` with `--reference_taxids`, for `--skip_alignment`, and for multiple reference FASTAs.
- `bin/summarise_removal.py` was checked by hand against example seqkit, Deacon and Kraken2 files.

Not yet done: a real (non-stub) run, nf-test tests for the new subworkflows, and pytest tests for `summarise_removal.py`. The existing nf-test and pytest suites in the repository still need porting.

## Repository layout

```
main.nf                                   entry point: parameter checks, samplesheet, workflow
workflows/reference_removal.nf            wires the steps together, builds the summary and MultiQC
subworkflows/local/
  utils_reference_removal.nf              parameter validation and samplesheet parsing
  prepare_reference.nf                    concatenate FASTAs, build the Deacon index
  read_qc.nf                              fastp, routed by platform
  reference_deplete.nf                    Deacon, then minimap2 + samtools
  taxonomic_screen.nf                     Kraken2 + KrakenTools
subworkflows/nf-core/                     installed by install_nfcore_components.sh
modules/local/
  deacon_search.nf                        Deacon in search mode (record of removed reads)
  read_accounting.nf                      per-sample summary row
modules/nf-core/                          installed by install_nfcore_components.sh
bin/summarise_removal.py                  builds the summary row
conf/base.config                          resources and retry rules
conf/modules.config                       per-tool arguments and publishing
conf/test.config                          test profile
nextflow.config                           parameters, profiles, plugins, manifest
nextflow_schema.json                      parameter schema
assets/schema_input.json                  samplesheet schema
assets/samplesheet.csv                    example samplesheet
install_nfcore_components.sh              installs the nf-core modules
tests/data/                               tiny test data
```

## nf-core components

| Component | Used for |
|---|---|
| `fastp` | Step 1 QC, all platforms |
| `deacon/index`, `deacon/filter` | Step 2 |
| `minimap2/align` | Step 3 alignment |
| `samtools/fastq` | Step 3 split unmapped (kept) from mapped (removed) |
| `kraken2/kraken2`, `krakentools/extractkrakenreads` | Step 4 |
| `untar` | Unpack a `.tar.gz` Kraken2 database |
| `find/concatenate` | Combine reference FASTAs |
| `seqkit/stats` | Raw and clean read counts |
| `multiqc` | Report |
| `utils_nfschema_plugin` (subworkflow) | Parameter validation and help |

Two small local modules remain:

- `DEACON_SEARCH` exists because nf-core `deacon/filter` always runs in deplete mode (`-d`). An upstream PR adding a mode input would let it go.
- `READ_ACCOUNTING` builds the summary row.

## Status and known gaps

- **Not run on real data yet.** Stub runs check how the steps connect, not what the tools do.
- **Deacon version.** The nf-core Deacon modules pin 0.15.0; the v2 pipeline used 0.17.0. Bumping the module upstream, or overriding its container, is worth doing.
- **Deacon summary fields.** The summary script reads `seqs_in`, `seqs_out` and `seqs_removed` from Deacon's JSON. Whether paired input is counted as reads or pairs should be confirmed on real output.
- **QC differences from Scylla.** The nf-core fastp module always adds `--detect_adapter_for_pe` for paired reads, which Scylla does not, and its fastp version (1.4.0) may differ from Scylla's container.
- **Overlapping taxids.** If `--reference_taxids` lists a taxon and one of its ancestors, Kraken2 counts are added twice.
- **Validation mode.** The v2 synthetic spike-in validation (pbsim3, dwgsim and the confusion-matrix report) is not part of this version. The plan is to rebuild it on the same `REFERENCE_DEPLETE` subworkflow, with the pbsim error model as a parameter instead of a site-specific path.

## Changes from v2

| Area | v2 | This version |
|---|---|---|
| QC | none | fastp with Scylla settings |
| Reference removal | Deacon only | Deacon, then minimap2 |
| Kraken2 screen | none | optional, PlusPF, flags residual reference |
| Samplesheet | positional columns, no platform; or `--sample_data_dir` | named columns with `platform`, schema-validated |
| Single-end Illumina | treated as long reads | handled as short reads |
| Modules | all hand-written | nf-core wherever possible |
| Deacon versions | index 0.16.0, filter 0.17.0 | one version for both |
| Resource caps | `check_max()` | `process.resourceLimits` |
| Parameter checks | manual | `nextflow_schema.json` via nf-schema |
| Summary | per-sample Deacon JSON | `removal_summary.tsv` across all stages |
| Validation mode | included | deferred to a later phase |
