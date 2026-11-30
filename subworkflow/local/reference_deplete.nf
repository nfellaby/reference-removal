/*
    Two-stage reference removal.

    Stage 1  Deacon (minimizer matching, fast, alignment-free)
             DEACON_FILTER (nf-core, deplete mode)  -> reads with reference minimizers removed
             DEACON_SEARCH (local, search mode)     -> optional record of what stage 1 removed

    Stage 2  Alignment, catching divergent reference reads that share too few minimizers
             MINIMAP2_ALIGN for every platform, preset from meta.platform:
             illumina -x sr (paired reads aligned as pairs), ont -x map-ont, pacbio -x map-hifi
             Output is name-sorted (samtools sort -n) so samtools fastq keeps mates together.
             SAMTOOLS_FASTQ (unmapped)  -> final cleaned reads
             SAMTOOLS_FASTQ (mapped)    -> optional record of what stage 2 removed

    Paired-end rule: a pair is removed if EITHER mate is assigned to the reference
    (Deacon's default pair handling; samtools -f 12 keeps only pairs where both mates are unmapped).
*/

include { DEACON_FILTER                          } from '../../../modules/nf-core/deacon/filter/main'
include { DEACON_SEARCH                          } from '../../../modules/local/deacon_search/main'
include { MINIMAP2_ALIGN                         } from '../../../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_KEPT    } from '../../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_REMOVED } from '../../../modules/nf-core/samtools/fastq/main'

workflow REFERENCE_DEPLETE {

    take:
    ch_reads          // channel: [ val(meta), [ reads ] ]
    ch_deacon_index   // value:   [ val(meta), idx ]
    ch_minimap2_ref   // value:   [ val(meta), fasta|mmi ]  (may be empty if --skip_alignment)

    main:
    ch_multiqc = channel.empty()

    // ---------------------------------------------------------------- Stage 1: Deacon
    // nf-core DEACON_FILTER treats a List as paired, so single-end must be a bare path
    ch_deacon_in = ch_reads
        .combine( ch_deacon_index )
        .map { meta, reads, _meta_idx, idx -> [ meta, idx, meta.single_end ? reads[0] : reads ] }

    DEACON_FILTER ( ch_deacon_in )

    ch_deacon_reads = DEACON_FILTER.out.fastq_filtered
        .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }

    ch_deacon_removed = channel.empty()
    if (params.save_removed_reads) {
        DEACON_SEARCH ( ch_deacon_in )
        ch_deacon_removed = DEACON_SEARCH.out.fastq
    }

    // ---------------------------------------------------------------- Stage 2: alignment
    if (params.skip_alignment) {
        ch_clean_reads = ch_deacon_reads
        ch_aligned_removed = channel.empty()
    } else {
        // minimap2: reads, reference, bam_format, bam_index_extension, cigar_paf_format, cigar_bam
        MINIMAP2_ALIGN (
            ch_deacon_reads.map { meta, reads -> [ meta, meta.single_end ? reads[0] : reads ] },
            ch_minimap2_ref,
            true,
            '',
            false,
            false
        )

        ch_bam = MINIMAP2_ALIGN.out.bam

        // Kept = unmapped (flags set in conf/modules.config per single/paired)
        SAMTOOLS_FASTQ_KEPT ( ch_bam, false )
        // samtools writes unflagged (single-end) reads to READ_OTHER (-0), paired mates to -1/-2
        ch_clean_reads = SAMTOOLS_FASTQ_KEPT.out.fastq.filter { meta, _f -> !meta.single_end }
            .mix( SAMTOOLS_FASTQ_KEPT.out.other.filter { meta, _f -> meta.single_end } )
            .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }

        ch_aligned_removed = channel.empty()
        if (params.save_removed_reads) {
            SAMTOOLS_FASTQ_REMOVED ( ch_bam, false )
            ch_aligned_removed = SAMTOOLS_FASTQ_REMOVED.out.fastq.filter { meta, _f -> !meta.single_end }
                .mix( SAMTOOLS_FASTQ_REMOVED.out.other.filter { meta, _f -> meta.single_end } )
        }
    }

    emit:
    deacon_reads    = ch_deacon_reads              // [ meta, [ fastq ] ]  after stage 1
    deacon_json     = DEACON_FILTER.out.log        // [ meta, json ]
    clean_reads     = ch_clean_reads               // [ meta, [ fastq ] ]  after stage 2 (final)
    deacon_removed  = ch_deacon_removed            // [ meta, [ fastq ] ]  optional
    aligned_removed = ch_aligned_removed           // [ meta, [ fastq ] ]  optional
    multiqc         = ch_multiqc
}
