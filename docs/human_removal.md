# Removing human reads

This page lists the reference data each step needs to remove **human** reads, how to get it, and the matching pipeline parameters. Every step is optional: download only what the steps in your `--tools` need.

| Step | What it needs | Source | Download size | Parameter |
|---|---|---|---|---|
| `deacon` | Prebuilt `panhuman-1` minimizer index | Deacon project | 3.3 GB | `--deacon_index` |
| `minimap2` | Human genome FASTA (T2T-CHM13v2.0, or GRCh38) | T2T consortium / NCBI | ~0.9 GB gzipped | `--reference` (or `--minimap2_index`) |
| `minimap2` (paired-end Illumina) | bowtie2 index of the same genome | build, or Hostile | ~4 GB | `--bowtie2_index` |
| `diamond` | Human reference proteome (protein FASTA) | UniProt `UP000005640` | ~25 MB gzipped | `--diamond_proteins` (or `--diamond_db`) |
| `kraken2` | Kraken2 PlusPF database (includes human) | Ben Langmead's index collection | ~77 GB unpacked | `--kraken2_db` |
| `kraken2` | Human NCBI taxid | NCBI Taxonomy | – | `--reference_taxids 9606` |

Put everything in one folder, for example:

```bash
mkdir -p refs/human && cd refs/human
```

## deacon: panhuman-1 index

The Deacon authors publish a prebuilt index, `panhuman-1` (k=31, w=15). It combines the HPRC Year 1 assemblies, CHM13v2.0 and GRCh38.p14, with minimizers shared with bacteria (FDA-ARGOS) and viruses (RefSeq) taken out so microbial reads are not removed by mistake. This is the index the [Deacon paper](https://doi.org/10.1101/2025.06.09.658732) benchmarks.

```bash
curl -LO https://objectstorage.uk-london-1.oraclecloud.com/n/lrbvkel2wjot/b/human-genome-bucket/o/deacon/3/panhuman-1.k31w15.idx
```

A Zenodo copy is at <https://zenodo.org/records/17288185>. Newer Deacon releases can also fetch it with `deacon index fetch panhuman-1.k31w15.idx`.

- Use the `.idx` file, not the smaller `.pidx` (probabilistic) one: the Deacon version in the nf-core module (0.15.0) reads index format 3 `.idx` files.
- Passing `--deacon_index` skips the index build, so `--deacon_kmer` and `--deacon_window` have no effect.
- Deacon needs about 5 GB of RAM with this index.

To build your own instead (for example from a single genome), give `--reference human.fa` without `--deacon_index`, and the pipeline runs `deacon index build`. This does not subtract microbial minimizers, so `panhuman-1` is the better choice.

## minimap2: human genome FASTA

Use the T2T-CHM13v2.0 analysis set (complete, gap-free, includes chrY and the mitochondrion):

```bash
curl -LO https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
```

Or GRCh38 without alt contigs, which is what many existing host-removal tools use:

```bash
curl -LO https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
```

Pass it with `--reference chm13v2.0.fa.gz`. Both FASTAs can be given (`--reference chm13v2.0.fa.gz,GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`) and are concatenated, but CHM13 alone is usually enough.

**Resources.** By default minimap2 indexes the FASTA inside every alignment task. For a 3 Gb genome that takes several minutes and roughly 12 to 16 GB of RAM per task. The default resource cap is 10 GB, so raise it (see [Profiles and configuration](../README.md#profiles-and-configuration)):

```groovy
// human.config
process {
    resourceLimits = [ cpus: 16, memory: 64.GB, time: 24.h ]
    withName: 'MINIMAP2_ALIGN' { cpus = 8; memory = 24.GB }
}
```

**Prebuilt index.** If every sample in the run is on the same platform, build a `.mmi` once and pass `--minimap2_index` instead of re-indexing per sample. The preset must match the platform (`sr` for Illumina, `map-ont` for ONT, `map-hifi` for PacBio HiFi):

```bash
minimap2 -x sr      -d chm13v2.0.sr.mmi      chm13v2.0.fa.gz   # Illumina-only runs
minimap2 -x map-ont -d chm13v2.0.map-ont.mmi chm13v2.0.fa.gz   # ONT-only runs
```

For a mixed run, leave `--minimap2_index` unset and give `--reference`.

## minimap2 step, paired-end Illumina: bowtie2 index

Paired-end Illumina samples are aligned with bowtie2 instead of minimap2. Without `--bowtie2_index`, the pipeline builds a bowtie2 index from `--reference`, which for a human genome takes a few hours and is redone in every new work directory. Build or download one once instead.

Build it from CHM13 (a few hours, about 16 GB of RAM):

```bash
mkdir chm13v2.0_bowtie2
bowtie2-build --threads 16 chm13v2.0.fa.gz chm13v2.0_bowtie2/chm13v2.0
```

Or use [Hostile](https://github.com/bede/hostile)'s prebuilt T2T-CHM13 + HLA index, which can also be masked against bacterial and viral genomes so fewer microbial reads are removed (see the index table in the Hostile README):

```bash
hostile index fetch --name human-t2t-hla --bowtie2      # cached under ~/.local/share/hostile/
```

Copy the folder that holds the `*.bt2` files next to your other references and pass it with `--bowtie2_index refs/human/chm13v2.0_bowtie2`.

## diamond: human proteins

Use the UniProt human reference proteome (`UP000005640`, one canonical protein per gene, about 20,600 proteins):

```bash
curl -LO https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz
```

Pass it with `--diamond_proteins UP000005640_9606.fasta.gz` and the pipeline builds the DIAMOND database (published to `reference/`). To build it once and reuse it:

```bash
diamond makedb --in UP000005640_9606.fasta.gz -d human_proteome   # writes human_proteome.dmnd
```

Then pass `--diamond_db human_proteome.dmnd`. Use DIAMOND 2.2.x so the database matches the nf-core module.

**Caution: tighten the defaults for human.** Many human proteins (ribosomal proteins, chaperones, metabolic enzymes) are conserved with bacterial and fungal proteins. With the default `--diamond_args` (`--evalue 1e-5 --max-target-seqs 1`), microbial reads from those genes can match a human protein and be removed. Require high identity, for example:

```bash
--diamond_args '--evalue 1e-5 --max-target-seqs 1 --id 90'
```

`--id 90` is a starting point, not a validated threshold. Check how many reads DIAMOND removes from a sample known to contain no human DNA (for example a mock community) before relying on it. For human removal, DIAMOND is best used after Deacon and minimap2, to catch the few divergent reads they miss, not on its own.

## kraken2: PlusPF database and taxid

PlusPF is the standard Kraken2 database (RefSeq archaea, bacteria, viruses, plasmids, **human** and UniVec_Core) plus protozoa and fungi. Because it contains the human genome, Kraken2 can assign reads to *Homo sapiens*.

Find the latest PlusPF build on the index page, <https://benlangmead.github.io/aws-indexes/k2>, and download it. The file name carries a release date:

```bash
# replace YYYYMMDD with the date of the latest PlusPF release on the page above
curl -LO https://genome-idx.s3.amazonaws.com/kraken/k2_pluspf_YYYYMMDD.tar.gz
```

Pass either the `.tar.gz` (the pipeline unpacks it) or the unpacked folder (faster on repeat runs):

```bash
mkdir k2_pluspf && tar -xzf k2_pluspf_YYYYMMDD.tar.gz -C k2_pluspf
```

Human is NCBI taxid **9606** (*Homo sapiens*). Pass `--reference_taxids 9606`; child taxa are always included.

**Resources.** Kraken2 loads the whole database into memory: about 77 GB for PlusPF. `KRAKEN2_KRAKEN2` requests 48 GB by default, so raise it (and the overall cap):

```groovy
process {
    resourceLimits = [ cpus: 16, memory: 128.GB, time: 24.h ]
    withName: 'KRAKEN2_KRAKEN2' { memory = 96.GB }
}
```

If the machine has less memory, a capped build (`k2_pluspf_08gb` or `k2_pluspf_16gb` on the same page) fits in 8 or 16 GB. It still contains human, but it is less sensitive.

Only reads that Kraken2 assigns to 9606 or below are removed. Reads it leaves unclassified, or assigns only to higher ranks such as *Hominidae* or *Primates*, are kept.

## Putting it together

All four steps on a mixed Illumina and ONT run:

```bash
nextflow run main.nf -profile docker -c human.config \
    --input            samplesheet.csv \
    --tools            deacon,minimap2,diamond,kraken2 \
    --reference_name   human \
    --deacon_index     refs/human/panhuman-1.k31w15.idx \
    --reference        refs/human/chm13v2.0.fa.gz \
    --bowtie2_index    refs/human/chm13v2.0_bowtie2 \
    --diamond_db       refs/human/human_proteome.dmnd \
    --diamond_args     '--evalue 1e-5 --max-target-seqs 1 --id 90' \
    --kraken2_db       refs/human/k2_pluspf \
    --reference_taxids 9606 \
    --outdir           results_human
```

`--deacon_index` covers the Deacon step, so `--reference` is used only by minimap2.

The two fastest, lowest-memory steps alone (about 5 GB for Deacon, plus the minimap2 resources above):

```bash
nextflow run main.nf -profile docker -c human.config \
    --input samplesheet.csv \
    --tools deacon,minimap2 \
    --deacon_index refs/human/panhuman-1.k31w15.idx \
    --reference    refs/human/chm13v2.0.fa.gz \
    --outdir       results_human
```

## Data protection

Human reads are personal data. With `--save_removed_reads`, the pipeline writes the removed human reads to `removed_reads/`. Leave it off unless you need them, and handle that folder under your data governance rules if you turn it on.
