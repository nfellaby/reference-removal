# reference-removal

A Nextflow (DSL2) pipeline that removes reads derived from one or more **reference sequences** (spike-ins, internal controls, host) from metagenomic FASTQ data, and reports how much was removed and whether any reference signal is left.

You choose which steps run with `--tools`: any of `deacon`, `minimap2`, `diamond` and `kraken2` (default `deacon,minimap2`).

> **Status: in development on `refactor/nf-core`.** This is the nf-core-based redesign of v2. The code passes `nextflow lint` and `-stub-run` tests, but it has **not yet been run on real data**. See [Status and known gaps](#status-and-known-gaps).

## Contents

- [Overview](#overview)
- [Choosing steps with --tools](#choosing-steps-with---tools)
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
- [Validation mode](#validation-mode)
- [Profiles and configuration](#profiles-and-configuration)
- [Testing](#testing)
- [Repository layout](#repository-layout)
- [nf-core components](#nf-core-components)
- [Status and known gaps](#status-and-known-gaps)
- [Changes from v2](#changes-from-v2)

## Overview

```
samplesheet ─> QC ──────> [deacon] ──────────> [diamond] ─────────> [kraken2] ──────────> [minimap2] ─────────> clean reads
               fastp      minimizer depletion   blastx vs reference   PlusPF + KrakenTools   minimap2 + samtools
               (Scylla)   vs reference index    proteins, drop hits   drop reads assigned to keep unmapped reads
                                ▲                      ▲              --reference_taxids           ▲
             reference FASTA(s) ┴── combined once ─────┼───────────────────────────────────────────┘
                                         --diamond_db or --diamond_proteins

every sample ──> seqkit stats after every stage + Kraken2 report ──> summary/removal_summary.tsv, MultiQC
```

Steps in `[brackets]` run only when named in `--tools`, **in the order you list them** (shown here for `--tools deacon,diamond,kraken2,minimap2`). The removal steps are complementary:

- **Deacon** matches minimizers, so it is fast and removes near-identical reference reads, but can miss divergent ones.
- **DIAMOND** searches the reads, translated in all six frames, against the reference's **proteins**. It catches reads too divergent at nucleotide level, such as other strains of a virus.
- **Kraken2** classifies reads against a broad database (normally PlusPF) and removes any read assigned to the reference taxa (`--reference_taxids`, children included). Its report shows how many reference reads reached it, and the summary table flags samples where that is high.
- **minimap2** aligns at nucleotide level and catches reference reads that share too few minimizers for Deacon to call them. Listed last, it is the final check at the end of the analysis.

Each sample is routed by the `platform` column of the samplesheet, so single-end Illumina and long reads are handled correctly in the same run.

## Choosing steps with --tools

`--tools` takes a comma-separated list of removal steps, in lower case:

| `--tools` value | What runs | Needs |
|---|---|---|
| `deacon,minimap2` (default) | QC, Deacon, minimap2 | `--reference` (or `--deacon_index` and `--minimap2_index`) |
| `deacon` | QC, Deacon | `--reference` or `--deacon_index` |
| `minimap2` | QC, minimap2 | `--reference` or `--minimap2_index` |
| `diamond` | QC, DIAMOND | `--diamond_db` or `--diamond_proteins` |
| `kraken2` | QC, Kraken2 | `--kraken2_db` and `--reference_taxids` |
| `deacon,diamond,kraken2,minimap2` | everything, alignment last | all of the above |

Rules:

- Steps run **in the order you list them**, each at most once: `--tools deacon,diamond,kraken2,minimap2` aligns last, `--tools minimap2,deacon` aligns first. The default is `deacon,minimap2`. The first step listed is scored on all reads in validation, so it is measured on its own. Listing a step twice stops the run.
- QC always runs, unless `--skip_qc` is set.
- Only the indexes for the chosen steps are built, so `--tools diamond` needs no nucleotide `--reference`.
- The final reads go to `clean_reads/<sample>/`, from the last step in `--tools`.
- An unknown name, or a list with no steps, stops the run before anything starts.

## Pipeline steps

| # | Step | Tool (nf-core module) | Illumina (SE or PE) | ONT / PacBio |
|---|---|---|---|---|
| 0 | Reference prep | `find/concatenate`, `deacon/index`, `diamond/makedb` | Concatenate all reference FASTAs into one; build a Deacon index and a DIAMOND database once, only for the chosen steps | same |
| 1 | QC | `fastp` | fastp defaults + `--low_complexity_filter` | `--disable_adapter_trimming --low_complexity_filter --qualified_quality_phred 10` |
| `deacon` | Deacon depletion | `deacon/filter` | deplete mode, `--abs-threshold 2 --rel-threshold 0.01` | same |
| `deacon` | Deacon removed reads (optional) | local `DEACON_SEARCH` | search mode, keeps what Deacon removed | same |
| `diamond` | Build the query | `find/concatenate` | R1 and R2 concatenated into one query file | reads used as they are |
| `diamond` | Translated search | `diamond/blastx` | `--evalue 1e-5 --max-target-seqs 1` | adds `--frameshift 15 --range-culling` |
| `diamond` | Drop reads with a hit | local `DIAMOND_REMOVE` (seqkit) | a pair is dropped if either mate has a hit | any read with a hit |
| `kraken2` | Classify, then drop reads | `kraken2/kraken2`, `krakentools/extractkrakenreads`, `untar` | PlusPF; KrakenTools `--exclude` keeps every read not assigned to `--reference_taxids` (children included, unclassified reads kept); a pair is classified as one fragment, so mates stay together | same |
| `minimap2` | Alignment | `minimap2/align` | `-x sr`, mates aligned as pairs | `-x map-ont` (ONT) or `-x map-hifi` (PacBio) |
| `minimap2` | Keep unmapped | `samtools/fastq` | `-f 12 -F 2304`: only pairs where **both** mates are unmapped | `-f 4 -F 2304` |
| `minimap2` | Aligned removed reads (optional) | `samtools/fastq` | `-G 12 -F 2304` | `-F 2308` |
| – | Read counts | `seqkit/stats` | after every stage: raw, QC and each removal step that ran | same |
| – | Summary | local `READ_ACCOUNTING` | one TSV row per sample, combined into `removal_summary.tsv` | same |
| – | Report | `multiqc` | fastp and Kraken2 results | same |

Notes on the choices:

- **QC matches mSCAPE/Scylla.** The fastp arguments are taken from [artic-network/scylla](https://github.com/artic-network/scylla) `modules/preprocess.nf` (commit `45741e1`). Both argument strings are parameters, so they can be changed per run.
- **Paired-end rule.** A pair is removed if *either* mate is assigned to the reference, in every removal step: Deacon (its default), minimap2 and DIAMOND. Kraken2 classifies the pair as one fragment, so both mates go together there too.
- **DIAMOND needs proteins.** It does not use `--reference`. Give a prebuilt `--diamond_db` (`.dmnd`), or a protein FASTA of the reference with `--diamond_proteins` and the pipeline builds the database. A read with any hit passing `--diamond_args` is removed. Read IDs are matched with any `/1` or `/2` suffix dropped, so both mates go together.
- **One aligner.** minimap2 is used for every platform; the preset is chosen from `platform`. Its BAM output is name-sorted (`samtools sort -n`) so `samtools fastq` keeps mates together.
- **Secondary and supplementary alignments** are never written to FASTQ (`-F 2304`).

## Requirements

- [Nextflow](https://www.nextflow.io/) **25.04.0 or later** (`manifest.nextflowVersion = '!>=25.04.0'`).
- The [nf-schema](https://github.com/nextflow-io/nf-schema) plugin **3.0.0** (downloaded automatically by Nextflow on first run).
- One of Docker, Singularity/Apptainer, or Conda/Mamba. Every process pins its own container or Conda environment.
- [nf-core/tools](https://nf-co.re/docs/nf-core-tools) 3.3 or later, only to install the nf-core modules (see [Installation](#installation)).
- For `diamond`: the reference organism's proteins, as a DIAMOND database or a protein FASTA.
- For `kraken2`: a Kraken2 database, normally [PlusPF](https://benlangmead.github.io/aws-indexes/k2) (directory or `.tar.gz`). PlusPF is roughly 77 GB and Kraken2 loads it into memory. `KRAKEN2_KRAKEN2` requests 48 GB by default (`conf/base.config`), so raise it for the full PlusPF or add `--memory-mapping` via `ext.args`.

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
              diamond/makedb  diamond/blastx
              kraken2/kraken2  krakentools/extractkrakenreads
              untar  find/concatenate  seqkit/stats  multiqc
subworkflow:  utils_nfschema_plugin
```

The script is safe to re-run: components that are already installed are skipped, so after a pipeline update that adds modules, running it again installs only the new ones. `bash install_nfcore_components.sh --update` also updates the installed components to their latest nf-core versions.

`bin/summarise_removal.py` must be executable (`chmod +x bin/summarise_removal.py`); Nextflow adds `bin/` to each task's `PATH`.

## Quick start

```bash
nextflow run main.nf -profile docker \
    --input      samplesheet.csv \
    --reference  reference.fasta \
    --outdir     results
```

That runs the default steps, `deacon,minimap2`. All four steps:

```bash
nextflow run main.nf -profile docker \
    --input            samplesheet.csv \
    --tools            deacon,minimap2,diamond,kraken2 \
    --reference        'refs/*.fasta' \
    --diamond_proteins refs/proteins.faa \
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

> **Removing human reads?** [docs/human_removal.md](docs/human_removal.md) lists the reference data for each step (the Deacon `panhuman-1` index, the CHM13 genome, the UniProt human proteome, the Kraken2 PlusPF database and taxid 9606), with download commands, resource settings and a full example command.

`--reference` takes:

- one FASTA: `--reference tmv.fasta`
- a comma-separated list: `--reference tmv.fasta,lambda.fasta`
- a quoted glob: `--reference 'refs/*.fasta'`

When there is more than one FASTA they are concatenated (sorted by file name) into a single reference named by `--reference_name` (default `reference`), so Deacon and minimap2 always see exactly the same sequences.

Prebuilt indexes skip the matching build:

- `--deacon_index ref.idx` skips `DEACON_INDEX`. It must be built with the same Deacon version as `deacon/filter` (0.15.0 in the current nf-core module).
- `--minimap2_index ref.mmi` is used in place of the FASTA. A `.mmi` is tied to the preset it was built with, so only use it when **every sample in the run** uses that preset (for example, an ONT-only run with a `map-ont` index). Otherwise leave it unset and minimap2 indexes the FASTA on the fly, which is fast for spike-in-sized references.

With no `--reference`, give the prebuilt index for each nucleotide step you chose: `--deacon_index` for `deacon`, `--minimap2_index` for `minimap2`.

DIAMOND works on proteins, so it takes its own input: `--diamond_db ref.dmnd`, or `--diamond_proteins ref.faa` to build one (published to `reference/`). A prebuilt `.dmnd` must come from a DIAMOND version compatible with the nf-core module (2.2.1).

## Parameters

All parameters are defined in `nextflow.config` and validated against `nextflow_schema.json`.

### Input and output

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV (see above). |
| `--outdir` | required | Output directory. |
| `--publish_dir_mode` | `copy` | How results are published: `symlink`, `rellink`, `link`, `copy`, `copyNoFollow` or `move`. |

### Step selection

| Parameter | Default | Description |
|---|---|---|
| `--tools` | `deacon,minimap2` | Removal steps to run, comma-separated: any of `deacon`, `minimap2`, `diamond`, `kraken2`. See [Choosing steps with --tools](#choosing-steps-with---tools). |

### Reference

| Parameter | Default | Description |
|---|---|---|
| `--reference` | `null` | Reference FASTA(s): path, comma-separated list or quoted glob. |
| `--reference_name` | `reference` | Name for the combined reference and its indexes. |
| `--deacon_index` | `null` | Prebuilt Deacon index (`.idx`). |
| `--minimap2_index` | `null` | Prebuilt minimap2 index (`.mmi`); see the preset caveat above. |
| `--diamond_db` | `null` | Prebuilt DIAMOND database (`.dmnd`) of reference proteins. |
| `--diamond_proteins` | `null` | Protein FASTA of the reference, to build the DIAMOND database from. |

### QC (fastp)

| Parameter | Default | Description |
|---|---|---|
| `--skip_qc` | `false` | Skip QC; raw reads go straight to the first removal step. |
| `--fastp_short_args` | `--low_complexity_filter` | fastp arguments for Illumina reads (Scylla default). |
| `--fastp_long_args` | `--disable_adapter_trimming --low_complexity_filter --qualified_quality_phred 10` | fastp arguments for ONT and PacBio reads (Scylla default). |
| `--adapter_fasta` | `null` | Custom adapter FASTA for Illumina reads. |
| `--save_qc_failed_reads` | `false` | Publish reads that fail fastp filters to `qc/fastp/`. |

### deacon

| Parameter | Default | Description |
|---|---|---|
| `--deacon_kmer` | `31` | k-mer length used to build the index. |
| `--deacon_window` | `15` | Minimizer window used to build the index. |
| `--deacon_abs_threshold` | `2` | Minimum number of minimizer hits to call a read reference. |
| `--deacon_rel_threshold` | `0.01` | Minimum fraction of a read's minimizers that must hit. |

### minimap2

| Parameter | Default | Description |
|---|---|---|
| `--minimap2_args` | `null` | Extra minimap2 arguments for every platform (the preset is set automatically). |
| `--pacbio_preset` | `map-hifi` | minimap2 preset for PacBio reads: `map-hifi` or `map-pb` (CLR). |
| `--save_removed_reads` | `false` | Publish the reads each removal step removed (Deacon, minimap2, DIAMOND, Kraken2) to `removed_reads/`. |

### diamond

| Parameter | Default | Description |
|---|---|---|
| `--diamond_args` | `--evalue 1e-5 --max-target-seqs 1` | DIAMOND blastx arguments for every platform. A read with any hit is removed, so these set how strict removal is (add `--id 80` or `--sensitive`, for example). |
| `--diamond_long_args` | `--frameshift 15 --range-culling` | Added for ONT and PacBio reads: frameshift-tolerant alignment, and hits reported along the whole read. |

### kraken2

| Parameter | Default | Description |
|---|---|---|
| `--kraken2_db` | `null` | Kraken2 database directory or `.tar.gz` (normally PlusPF). Required when `--tools` includes `kraken2`. |
| `--kraken2_confidence` | `0.0` | Kraken2 `--confidence` (0 to 1). |
| `--reference_taxids` | `null` | NCBI taxids of the reference organism(s), space or comma separated, e.g. `'12242 10710'` (TMV, lambda). Children are included. **Required for `kraken2`**: reads assigned to these taxa are removed. |
| `--residual_reference_threshold` | `0.0` | A sample is flagged when the reference fraction of the reads *entering* Kraken2 (what the earlier steps missed) is above this. `0.0` flags any. |

### Reporting and generic

| Parameter | Default | Description |
|---|---|---|
| `--skip_multiqc` | `false` | Skip MultiQC. |
| `--help` | `false` | Print parameter help and exit. |
| `--validate_params` | `true` | Validate parameters against the schema. |

Advanced: per-tool arguments can also be changed through `ext.args` in a custom config (see `conf/modules.config`).

## Usage examples

**Deacon only, several spike-in references:**

```bash
nextflow run main.nf -profile singularity \
    --input samplesheet.csv \
    --tools deacon \
    --reference tmv.fasta,lambda.fasta,phix.fasta --reference_name spikeins \
    --outdir results_deacon_only
```

**DIAMOND only, with a prebuilt protein database:**

```bash
nextflow run main.nf -profile docker \
    --input samplesheet.csv \
    --tools diamond \
    --diamond_db tmv_proteins.dmnd \
    --diamond_args '--evalue 1e-5 --max-target-seqs 1 --sensitive' \
    --outdir results_diamond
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
    --tools deacon,minimap2,kraken2 --kraken2_db /db/k2_pluspf --reference_taxids 12242 \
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
├── clean_reads/<sample>/            final reads, from the last removal step that ran
│   ├── <sample>.clean_{1,2,other}.fastq.gz     minimap2 last (the default)
│   ├── <sample>.diamond.clean{,_1,_2}.fastq.gz diamond last
│   ├── <sample>.deacon{,_1,_2}.fq.gz           deacon last
│   └── <sample>.kraken2.clean.extracted_kraken2_read{,_1,_2}.fastq.gz   kraken2 last
├── summary/
│   └── removal_summary.tsv          one row per sample (see below)
├── qc/
│   ├── fastp/                       <sample>.fastp.{html,json,log}  (+ *.fail.fastq.gz with --save_qc_failed_reads)
│   └── stats/                       <sample>.<stage>.tsv for raw, qc and each removal step (seqkit stats)
├── deacon/                          <sample>.deacon.json  (Deacon summary per sample)
├── diamond/<sample>/                <sample>.diamond_hits.txt (blastx hits) and .log
├── reference/                       Deacon index and DIAMOND database, when built
├── removed_reads/<sample>/          only with --save_removed_reads
│   ├── <sample>.deacon_removed*.fq.gz           removed by Deacon
│   ├── <sample>.aligned_removed_*.fastq.gz      removed by minimap2
│   ├── <sample>.diamond.removed*.fastq.gz       removed by DIAMOND
│   └── <sample>.kraken2.removed.extracted_kraken2_read*.fastq.gz   removed by Kraken2
├── kraken2/<sample>/                <sample>.kraken2.report.txt, only with kraken2 in --tools
├── multiqc/                         multiqc_report.html (fastp, Kraken2)
└── pipeline_info/                   execution report, timeline, trace and DAG
```

When minimap2 is the last step, single-end clean reads end in `_other.fastq.gz` because `samtools fastq` writes reads without a read-1/read-2 flag to that stream.

## The removal summary table

`summary/removal_summary.tsv` has one row per sample, sorted by sample ID. The columns are the same whichever steps ran; a step that did not run shows `NA`. Every count comes from `seqkit stats` on that stage's FASTQ files.

| Column | Meaning |
|---|---|
| `sample`, `platform`, `layout` | From the samplesheet; `layout` is `single` or `paired`. |
| `tools` | The `--tools` value the run used. |
| `reads_raw` | Reads in the input FASTQ(s). Paired samples count both mates. |
| `reads_after_qc` | Reads after fastp (`NA` with `--skip_qc`). |
| `removed_qc` | `reads_raw − reads_after_qc`. |
| `removed_deacon` | Reads into Deacon minus reads out. |
| `removed_diamond` | Reads into DIAMOND minus reads with no hit. |
| `removed_kraken2` | Reads into Kraken2 minus reads kept. |
| `removed_minimap2` | Reads into minimap2 minus reads kept (unmapped). |
| `reads_clean` | Reads after the last removal step. |
| `pct_retained` | `100 × reads_clean / reads_raw`. |
| `kraken2_fragments` | All fragments entering Kraken2, classified or not (a pair counts once). Only when `kraken2` is in `--tools`. |
| `kraken2_reference_fragments` | Fragments Kraken2 assigned to `--reference_taxids`, children included, and so removed. |
| `kraken2_reference_fraction` | `kraken2_reference_fragments / kraken2_fragments`. |
| `kraken2_reference_taxa` | Which reference taxa were hit, as `name(taxid):count`. |
| `residual_reference_flag` | `FLAG` if the fraction is above `--residual_reference_threshold`, else `ok`. A flag means Deacon and DIAMOND (when selected) left reference reads that Kraken2 had to catch. |

Missing values are written as `NA`.

## Validation mode

`--validate` measures how well the chosen `--tools` remove the reference **on your own samples**. Instead of a normal run, for each sample in the samplesheet it:

1. **Simulates reads from `--reference`** that match the sample's platform and layout:
   - Illumina: [wgsim](https://github.com/lh3/wgsim) (nf-core `wgsim`), `--validation_spike_reads` read pairs of `--validation_read_length` bp. Single-end samples use read 1 only.
   - ONT and PacBio: [PBSIM3](https://github.com/yukiteruono/pbsim3) (local module, same container as v2), with the error model and accuracy set by `--validation_pbsim_ont_args` / `--validation_pbsim_pacbio_args`. PBSIM3 takes a depth rather than a read count, so the pipeline sets the depth to give about `--validation_spike_reads` reads. A `--depth` in the args is used as given instead. The pipeline sets `--strategy wgs`, `--genome`, `--pass-num 1` and `--prefix` itself, so leave those out.
   - ONT and PacBio with `--validation_simulator badread`: [Badread](https://github.com/rrwick/Badread) (local module) instead, set by `--validation_badread_ont_args` / `--validation_badread_pacbio_args`. These default to 5x coverage of the reference (`--quantity 5x`) rather than a read count. Badread writes realistic per-base qualities, so its reads need no quality rewrite. It is single-threaded and slow, so on a large reference such as a whole human genome, lower `--quantity` or give an absolute amount (for example `--quantity 50M`).
   - Reusing reads: give pre-made synthetic reads with `--validation_synthetic_illumina 'R1.fastq.gz,R2.fastq.gz'`, `--validation_synthetic_ont reads.fastq.gz` or `--validation_synthetic_pacbio reads.fastq.gz`, and that platform's samples skip simulation. Single-end Illumina samples use R1 only. Reads are simulated once per platform and shared by every sample on that platform. Each run publishes them, untagged, to `validation/synthetic_reads/<platform>/` (`illumina.synthetic_R1.fastq`/`_R2.fastq`, `ont.synthetic.fastq.gz`, `pacbio.synthetic.fastq.gz`), so those files can be passed straight back in. Platforms without pre-made reads are still simulated from `--reference`, and if every platform in the samplesheet has pre-made reads, `--reference` is only needed by the removal steps themselves. Give R1 and R2 file names that sort in that order (`_R1`/`_R2`, `_1`/`_2`), and different file names.
2. **Spikes them into the sample.** Synthetic read names get the prefix `SYNREF_`; that is how they are told apart later. The spiked sample is named `<sample>_spiked`.
3. **Runs the normal pipeline** on the spiked sample: QC, then the steps in `--tools`, with exactly the same settings as a real run.
4. **Counts synthetic and background reads after every stage**, and scores each step.

Synthetic reads should be removed (positives) and background reads should be kept (negatives). For each removal step, among the reads entering it:

| | removed | kept |
|---|---|---|
| **synthetic** (from the reference) | TP | FN |
| **background** (your sample) | FP | TN |

```bash
nextflow run main.nf -profile docker \
    --validate \
    --input samplesheet.csv \
    --reference tmv.fasta \
    --tools deacon,minimap2,diamond,kraken2 \
    --diamond_proteins tmv_proteins.faa \
    --kraken2_db /db/k2_pluspf --reference_taxids 12242 \
    --validation_spike_reads 20000 \
    --outdir results_validation
```

Choosing samples and inputs:

- **Use samples that do not contain the reference.** Every background read a step removes is counted as a false positive, so reference reads already in the sample make specificity look worse than it is.
- **`--reference` is required**, even with prebuilt indexes, because reads are simulated from it. DIAMOND and Kraken2 do not use it, so check that `--diamond_proteins`/`--diamond_db` and `--reference_taxids` describe the same organism. Otherwise those steps will look like they miss reads.
- **PacBio:** PBSIM3 simulates single-pass reads here. True HiFi needs multi-pass simulation plus `ccs`, which is not done; the default `--accuracy-mean 0.99` approximates HiFi accuracy.

### Validation outputs

```
<outdir>/validation/
├── validation_metrics.tsv                       all samples, one row per step (see below)
├── validation_by_accuracy.tsv                   per step and read-accuracy bin (see "Performance by read accuracy")
├── validation_group_quality.tsv                 read accuracy and length of the TP / FN / FP / TN reads, per step
├── validation_fp_fn_comparison.tsv              false negatives vs true positives, false positives vs true negatives
├── validation_distributions.tsv                 length, observed Q and true Q histograms of each group, per step
├── multiqc/                                     accuracy curves, plus the false negative / false positive report
├── <sample>/<sample>_spiked.missed_synthetic_reads.txt   synthetic reads that survived every step (FN)
└── synthetic_reads/<platform>/                  the simulated reads, one set per platform (+ PBSIM3 .maf.gz alignments);
                                                 with --validation_accuracy_sweep also one folder per level, <platform>_acc<level>/
```

The normal outputs (`clean_reads/`, `summary/removal_summary.tsv`, ...) are also written, for the `<sample>_spiked` samples.

`validation_metrics.tsv` columns:

| Column | Meaning |
|---|---|
| `sample`, `platform`, `layout`, `tools` | The background sample and run settings. |
| `step` | `qc`, each removal step that ran, then `overall` (all removal steps together, from the reads entering the first one to the final reads). |
| `synthetic_in`, `background_in`, `synthetic_out`, `background_out` | Reads entering and leaving the step, by origin. Paired samples count both mates. |
| `TP`, `FN`, `FP`, `TN` | As in the table above, for the reads entering that step. |
| `sensitivity` | TP / (TP + FN): share of the reference reads the step removed. |
| `specificity` | TN / (TN + FP): share of the sample's own reads the step kept. |
| `precision` | TP / (TP + FP): share of removed reads that really were reference. |
| `f1`, `accuracy` | The usual combinations of the above. |
| `false_negative_rate`, `false_positive_rate` | FN / (TP + FN) and FP / (FP + TN). |
| `share_of_synthetic_removed` | This step's share of all synthetic reads removed, showing what each step adds. |

The `qc` row shows only the in/out counts: fastp is not a reference-removal step, so its losses are reported but left out of the confusion matrix. Each step is scored on the reads that reach it, so later steps are measured on the harder reads the earlier ones missed.

**Each step in context; the first one on its own.** Steps are scored in the order they ran. The first step listed (for example `deacon` in `--tools deacon,...`) is scored on every read entering removal, so its row is its standalone sensitivity, specificity and false-positive rate, the same as a run with that tool alone. The `overall` row is the combined result of all the selected steps, and each row after the first shows what that step adds.

`missed_synthetic_reads.txt` lists the surviving synthetic read names. For Illumina these encode where the read was simulated from (`<contig>_<start>_<end>_...`); for PBSIM3 reads, look the names up in the PBSIM3 `.maf.gz` file; Badread headers carry the contig, strand and start-end position.

### Performance by read accuracy

To answer "at this sequencing accuracy, removal performs at this level", every read entering removal gets two accuracy scores, both on the Phred scale (Q10 = 90%, Q20 = 99%, Q30 = 99.9%):

- **Observed** (`measure = observed_q`): from the read's base qualities, as the mean error probability. Every read has one, so TP, FN, FP and TN can all be binned. This is the accuracy you would see, and filter on, in real data. PBSIM3 `errhmm` reads have flat qualities (rewritten to `--validation_errhmm_quality`), so they all fall in one observed bin; use the true identity for them.
- **True identity** (`measure = true_q`): from the simulator, for synthetic reads only (so TP and FN): Badread's `read_identity` header field, wgsim's sequencing-error count in the read name, or the PBSIM3 `.maf.gz` alignment. Reused reads (`--validation_synthetic_*`) keep it for Badread and wgsim, not PBSIM3.

`validation_by_accuracy.tsv` has one row per sample, step (in run order, then `overall`), measure and bin (`--validation_accuracy_bins`, default `0,10,15,20,25,30`), with `accuracy_range`, the TP/FN/FP/TN counts, `sensitivity`, `specificity`, `precision` and `false_positive_rate`. FP, TN and the rates that need them are `NA` for `true_q`. As in `validation_metrics.tsv`, each step is scored on the reads that reach it, and the first step listed in `--tools` is scored on all reads.

`validation_group_quality.tsv` gives, per sample, step and group (TP, FN, FP, TN), the read count and the 25th, 50th and 75th percentiles of observed Q, true Q and read length, for example to see whether the reference reads a step misses are the low-accuracy ones.

`validation_fp_fn_comparison.tsv` sets the errors against the correct calls, per sample and step: `FN_vs_TP` (reference reads the step missed against those it removed) and `FP_vs_TN` (sample reads it removed against those it kept), for each measure (`length`, `observed_q`, `true_q`). Each row has both read counts, both medians, `median_difference` (error minus correct) and `ks_d`, the two-sample Kolmogorov-Smirnov distance: near 0 the errors look like the correct calls, near 1 they are a different population, such as all short or all low-quality reads.

`validation_distributions.tsv` holds the histograms behind it: per sample, step, group and measure, the reads and share of the group's reads in each bin. Q bins are 1 Q wide; length bins are log-spaced, 20 per tenfold (each about 12% wide).

`validation/multiqc/` has two parts, one view per sample and step (plus `overall`):

- **Accuracy curves:** sensitivity against observed accuracy, false-positive rate against observed accuracy, and sensitivity against true identity. Each point is the middle of a bin; bins with fewer than `--validation_plot_min_reads` reads (default 10) are left out.
- **False negatives and false positives:** a table of the FN and FP counts and rates, with their median true Q, observed Q and length next to the TP and TN, and the Kolmogorov-Smirnov D for each; then the read length, observed Q and true Q distributions of TP, FN, FP and TN as overlaid lines (share of each group's reads), so you can see whether, say, the missed reference reads are the short or low-quality ones. Groups with fewer than `--validation_plot_min_reads` reads are left out.

Skipped with `--skip_multiqc`.

A single simulation clusters reads around one accuracy. To fill every bin, sweep it: `--validation_accuracy_sweep '0.85,0.90,0.95,0.98,0.99'` simulates once per level and spikes them all in, splitting `--validation_spike_reads` evenly. Each level sets wgsim's base error rate (`-e`), PBSIM3's `--accuracy-mean` or Badread's `--identity mean,mean+3,1.5`, on top of the usual simulator arguments. A `--depth` (PBSIM3) or `--quantity` (Badread) in those arguments applies to every level, so lower it when sweeping.

### Validation parameters

| Parameter | Default | Description |
|---|---|---|
| `--validate` | `false` | Run validation instead of a normal run. |
| `--validation_spike_reads` | `10000` | Synthetic reads per sample (read pairs for paired-end Illumina; approximate for long reads). |
| `--validation_read_length` | `150` | Synthetic Illumina read length. |
| `--validation_wgsim_args` | `-e 0.002 -r 0.001 -R 0.15 -d 300 -s 50` | Extra wgsim arguments: base error rate, mutation rate, indel fraction, insert size and its SD. |
| `--validation_simulator` | `pbsim3` | Long-read simulator for ONT and PacBio samples: `pbsim3` or `badread`. |
| `--validation_pbsim_ont_args` | `--method errhmm --errhmm ERRHMM-ONT-HQ.model --accuracy-mean 0.98 --length-mean 5000 --length-sd 3000` | PBSIM3 arguments for ONT. A bare model name is taken from PBSIM3's bundled `data/` folder; a path is used as given. |
| `--validation_pbsim_pacbio_args` | `--method errhmm --errhmm ERRHMM-SEQUEL.model --accuracy-mean 0.99 --length-mean 10000 --length-sd 3000` | PBSIM3 arguments for PacBio. |
| `--validation_badread_ont_args` | `--quantity 5x --error_model nanopore2023 --qscore_model nanopore2023 --identity 95,99,2.5 --length 5000,3000` | Badread arguments for ONT. Without `--quantity`, the pipeline simulates about `--validation_spike_reads` reads. |
| `--validation_badread_pacbio_args` | `--quantity 5x --error_model pacbio2021 --qscore_model pacbio2021 --identity 30,3 --length 10000,3000` | Badread arguments for PacBio. |
| `--validation_errhmm_quality` | `20` | Phred quality given to every base of PBSIM3 `errhmm` reads, which PBSIM3 writes as Q0. |
| `--validation_synthetic_illumina` | – | Pre-made synthetic Illumina reads, `'R1,R2'`, spiked in instead of simulating. |
| `--validation_synthetic_ont` | – | Pre-made synthetic ONT FASTQ, spiked in instead of simulating. |
| `--validation_synthetic_pacbio` | – | Pre-made synthetic PacBio FASTQ, spiked in instead of simulating. |
| `--validation_accuracy_sweep` | – | Accuracies to simulate at, e.g. `'0.85,0.90,0.95,0.98,0.99'`, so every accuracy bin gets reads. |
| `--validation_accuracy_bins` | `0,10,15,20,25,30` | Phred bin edges for `validation_by_accuracy.tsv`. |
| `--validation_plot_min_reads` | `10` | Accuracy plots leave out bins, and distribution plots leave out groups, with fewer reads than this. |
| `--validation_seed` | `42` | Random seed for all simulators. |

PBSIM3's error models (`--method errhmm`) write every base quality as `!` (Q0), so fastp's `--qualified_quality_phred 10` filter would remove every synthetic long read before any removal step runs. Validation therefore gives errhmm reads a fixed quality (`--validation_errhmm_quality`, Q20 by default) on every base. The simulated errors are unchanged; only the quality line is rewritten. With `--method qshmm` the simulated qualities are kept as they are.

Long-read test data simulated with errhmm outside the pipeline has the same problem. Rewrite its qualities first (Q20 here), or run it with `--skip_qc`:

```bash
zcat sim.fq.gz | awk 'NR % 4 == 0 { gsub(/./, "5") } { print }' | gzip > sim.q20.fq.gz
```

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
- `-stub-run` completes for the test profile, for multiple reference FASTAs, and for each `--tools` choice: `deacon`, `minimap2`, `diamond` (with `--diamond_db`), `kraken2`, `deacon,diamond,kraken2` listed out of order (with `--diamond_proteins`), all four, and `kraken2` with `--skip_qc`. An unknown tool name, `diamond` without a database and `kraken2` without `--reference_taxids` all stop the run with a clear message.
- `bin/summarise_removal.py` was checked by hand against example seqkit and Kraken2 files.
- `--validate` stub-runs with the default tools and with all four, and stops with a clear message without `--reference`. The spike-in and counting modules were run with real seqkit 2.13.0 (synthetic and background counts correct for single and paired samples), the PBSIM3 command line was checked with a stand-in `pbsim`, and `bin/validation_metrics.py` was checked by hand.
- The `DIAMOND_REMOVE` read-ID matching was checked with seqkit 2.13.0: a hit on one mate removes both mates, `/1` and `/2` suffixes are handled, and a sample with no hits keeps every read.

Not yet done: a real (non-stub) run, nf-test tests for the new subworkflows, and pytest tests for `summarise_removal.py`. The existing nf-test and pytest suites in the repository still need porting.

## Repository layout

```
main.nf                                   entry point: parameter checks, samplesheet, workflow
workflows/reference_removal.nf            wires the steps together, builds the summary and MultiQC
workflows/validation.nf                   --validate: simulate, spike in, run, score
subworkflows/local/
  utils_reference_removal.nf              parameter validation and samplesheet parsing
  prepare_reference.nf                    concatenate FASTAs, build the Deacon index and DIAMOND database
  read_qc.nf                              fastp, routed by platform
  reference_deplete.nf                    the chosen removal steps: Deacon, minimap2 + samtools, DIAMOND, Kraken2
  kraken2_remove.nf                       Kraken2 + KrakenTools: drop reads assigned to the reference taxa
subworkflows/nf-core/                     installed by install_nfcore_components.sh
modules/local/
  deacon_search.nf                        Deacon in search mode (record of removed reads)
  diamond_remove.nf                       drop reads with a DIAMOND hit (both mates of a pair)
  read_accounting.nf                      per-sample summary row
  pbsim3_simulate.nf                      validation: long-read simulation
  validation_spike.nf                     validation: tag synthetic reads and spike them in
  validation_count.nf                     validation: synthetic vs background counts per stage
  validation_summary.nf                   validation: per-step metrics
modules/nf-core/                          installed by install_nfcore_components.sh
bin/summarise_removal.py                  builds the summary row
bin/validation_metrics.py                 builds the validation metrics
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
| `fastp` | QC, all platforms |
| `deacon/index`, `deacon/filter` | `deacon` step |
| `minimap2/align` | `minimap2` step |
| `samtools/fastq` | `minimap2` step: split unmapped (kept) from mapped (removed) |
| `diamond/makedb`, `diamond/blastx` | `diamond` step |
| `kraken2/kraken2`, `krakentools/extractkrakenreads` | `kraken2` step: classify, then split kept and removed reads |
| `untar` | Unpack a `.tar.gz` Kraken2 database |
| `find/concatenate` | Combine reference FASTAs; join R1 and R2 into one DIAMOND query |
| `seqkit/stats` | Read counts after every stage |
| `wgsim` | Validation: Illumina read simulation |
| `multiqc` | Report |
| `utils_nfschema_plugin` (subworkflow) | Parameter validation and help |

Three small local modules remain for the normal run:

- `DEACON_SEARCH` exists because nf-core `deacon/filter` always runs in deplete mode (`-d`). An upstream PR adding a mode input would let it go.
- `DIAMOND_REMOVE` exists because nf-core `seqkit/grep` filters one file against one shared pattern file, so it cannot drop both mates of a pair using each sample's own hit list.
- `READ_ACCOUNTING` builds the summary row.
- Validation mode adds four: `PBSIM3_SIMULATE` (no nf-core PBSIM3 module exists), and `VALIDATION_SPIKE`, `VALIDATION_COUNT` and `VALIDATION_SUMMARY` for the spike-in and scoring.

## Status and known gaps

- **Not run on real data yet.** Stub runs check how the steps connect, not what the tools do.
- **Deacon version.** The nf-core Deacon modules pin 0.15.0; the v2 pipeline used 0.17.0. Bumping the module upstream, or overriding its container, is worth doing.
- **DIAMOND settings.** The defaults (`--evalue 1e-5`, any hit removes the read) have not been tuned on real data. Short reads give short translated alignments, so check the false-removal rate on a sample with no reference in it before relying on it.
- **DIAMOND query size.** For paired reads the nf-core blastx module decompresses the concatenated R1+R2 file before searching, which needs disk space of about the uncompressed read size.
- **QC differences from Scylla.** The nf-core fastp module always adds `--detect_adapter_for_pe` for paired reads, which Scylla does not, and its fastp version (1.4.0) may differ from Scylla's container.
- **Overlapping taxids.** If `--reference_taxids` lists a taxon and one of its ancestors, Kraken2 counts are added twice.
- **Validation simulators.** Illumina reads now come from wgsim (nf-core) instead of v2's dwgsim. PacBio validation uses single-pass PBSIM3 reads as a stand-in for HiFi.

## Changes from v2

| Area | v2 | This version |
|---|---|---|
| QC | none | fastp with Scylla settings |
| Reference removal | Deacon only | any of Deacon, minimap2, DIAMOND and Kraken2, chosen with `--tools` |
| Kraken2 | none | optional removal step (`--tools ...,kraken2`), PlusPF, removes reads assigned to the reference taxa and flags what earlier steps missed |
| Samplesheet | positional columns, no platform; or `--sample_data_dir` | named columns with `platform`, schema-validated |
| Single-end Illumina | treated as long reads | handled as short reads |
| Modules | all hand-written | nf-core wherever possible |
| Deacon versions | index 0.16.0, filter 0.17.0 | one version for both |
| Resource caps | `check_max()` | `process.resourceLimits` |
| Parameter checks | manual | `nextflow_schema.json` via nf-schema |
| Summary | per-sample Deacon JSON | `removal_summary.tsv` across all stages |
| Validation mode | separate PBSIM3/dwgsim workflow, site-specific model path | `--validate`: spikes wgsim/PBSIM3 reads into your own samples, runs the chosen `--tools`, reports TP/FP/TN/FN per step; models are parameters |
