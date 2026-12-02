/*
    Reference removal, built from the steps the user picks with --tools.

    Steps always run in this order, whatever order --tools lists them in:
    deacon -> diamond -> kraken2 -> minimap2. minimap2 alignment runs last, as the final
    check at the end of every analysis.

    deacon    Minimizer matching, fast and alignment-free.
              DEACON_FILTER (nf-core, deplete mode)   -> reads with reference minimizers removed
              DEACON_SEARCH (local, search mode)      -> optional record of what was removed

    diamond   Translated search (blastx) against reference PROTEINS, for reads too divergent
              at nucleotide level.
              FIND_CONCATENATE (paired: R1 + R2 into one query) -> DIAMOND_BLASTX (nf-core)
              -> DIAMOND_REMOVE (local: drop every read with a hit, optional removed record)

    kraken2   Taxonomic classification (PlusPF by default). Reads Kraken2 assigns to
              --reference_taxids (children included) are removed; see kraken2_remove.nf.
              Its report describes the reads entering it (after deacon and diamond).

    minimap2  Nucleotide alignment, last: catches divergent reads the earlier steps missed.
              MINIMAP2_ALIGN for every platform, preset from meta.platform:
              illumina -x sr (pairs aligned as pairs), ont -x map-ont, pacbio -x map-hifi.
              Output is name-sorted (samtools sort -n) so samtools fastq keeps mates together.
              SAMTOOLS_FASTQ (unmapped) -> kept;  SAMTOOLS_FASTQ (mapped) -> optional removed record

    Paired-end rule for every step: a pair is removed if EITHER mate is assigned to the reference.

    Every step's output is also emitted on `stage_reads` as [ meta, stage, reads ], so the
    workflow can count reads after each step for the summary table.
*/

include { DEACON_FILTER                            } from '../../modules/nf-core/deacon/filter/main'
include { DEACON_SEARCH                            } from '../../modules/local/deacon_search'
include { MINIMAP2_ALIGN                           } from '../../modules/nf-core/minimap2/align/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_KEPT    } from '../../modules/nf-core/samtools/fastq/main'
include { SAMTOOLS_FASTQ as SAMTOOLS_FASTQ_REMOVED } from '../../modules/nf-core/samtools/fastq/main'
include { FIND_CONCATENATE as CONCAT_DIAMOND_QUERY } from '../../modules/nf-core/find/concatenate/main'
include { DIAMOND_BLASTX                           } from '../../modules/nf-core/diamond/blastx/main'
include { DIAMOND_REMOVE                           } from '../../modules/local/diamond_remove'
include { KRAKEN2_REMOVE                           } from './kraken2_remove'

workflow REFERENCE_DEPLETE {

    take:
    ch_reads          // channel: [ val(meta), [ reads ] ]
    ch_deacon_index   // value:   [ val(meta), idx ]          (empty unless deacon is selected)
    ch_minimap2_ref   // value:   [ val(meta), fasta | mmi ]  (empty unless minimap2 is selected)
    ch_diamond_db     // value:   [ val(meta), dmnd ]         (empty unless diamond is selected)
    tools             // list:    selected tools, lower case

    main:
    ch_current     = ch_reads
    ch_stage_reads = channel.empty()
    ch_removed     = channel.empty()
    ch_deacon_json = channel.empty()
    ch_kraken2_rep = channel.empty()
    ch_multiqc     = channel.empty()

    // ---------------------------------------------------------------- deacon
    if ('deacon' in tools) {
        // nf-core DEACON_FILTER treats a List as paired, so single-end must be a bare path
        ch_deacon_in = ch_current
            .combine( ch_deacon_index )
            .map { meta, reads, _meta_idx, idx -> [ meta, idx, meta.single_end ? reads[0] : reads ] }

        DEACON_FILTER ( ch_deacon_in )

        ch_current = DEACON_FILTER.out.fastq_filtered
            .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, 'deacon', reads ] } )
        ch_deacon_json = DEACON_FILTER.out.log

        if (params.save_removed_reads) {
            DEACON_SEARCH ( ch_deacon_in )
            ch_removed = ch_removed.mix( DEACON_SEARCH.out.fastq )
        }
    }

    // ---------------------------------------------------------------- diamond
    if ('diamond' in tools) {
        // One query file per sample: paired mates are concatenated so a hit on either mate is found
        ch_diamond_in = ch_current.branch { meta, _reads ->
            single: meta.single_end
            paired: true
        }
        CONCAT_DIAMOND_QUERY ( ch_diamond_in.paired )
        ch_query = ch_diamond_in.single
            .map { meta, reads -> [ meta, reads[0] ] }
            .mix( CONCAT_DIAMOND_QUERY.out.file_out )

        // blastx: query, db, out_ext, blast_columns ('txt' = tabular -outfmt 6, qseqid is column 1)
        DIAMOND_BLASTX ( ch_query, ch_diamond_db, 'txt', 'qseqid sseqid pident length evalue bitscore' )

        // Join on meta so each sample's reads are filtered with its own hit list
        DIAMOND_REMOVE ( ch_current.join( DIAMOND_BLASTX.out.txt ) )

        ch_current = DIAMOND_REMOVE.out.reads
            .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, 'diamond', reads ] } )
        ch_removed     = ch_removed.mix( DIAMOND_REMOVE.out.removed )
    }

    // ---------------------------------------------------------------- kraken2
    if ('kraken2' in tools) {
        KRAKEN2_REMOVE ( ch_current )

        ch_current     = KRAKEN2_REMOVE.out.clean_reads
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, 'kraken2', reads ] } )
        ch_removed     = ch_removed.mix( KRAKEN2_REMOVE.out.removed )
        ch_kraken2_rep = KRAKEN2_REMOVE.out.report
        ch_multiqc     = ch_multiqc.mix( KRAKEN2_REMOVE.out.multiqc )
    }

    // ---------------------------------------------------------------- minimap2
    if ('minimap2' in tools) {
        // minimap2: reads, reference, bam_format, bam_index_extension, cigar_paf_format, cigar_bam
        MINIMAP2_ALIGN (
            ch_current.map { meta, reads -> [ meta, meta.single_end ? reads[0] : reads ] },
            ch_minimap2_ref,
            true,
            '',
            false,
            false
        )
        ch_bam = MINIMAP2_ALIGN.out.bam

        // Kept = unmapped (flags set in conf/modules.config per single/paired).
        // samtools writes unflagged (single-end) reads to READ_OTHER (-0), paired mates to -1/-2.
        SAMTOOLS_FASTQ_KEPT ( ch_bam, false )
        ch_current = SAMTOOLS_FASTQ_KEPT.out.fastq.filter { meta, _f -> !meta.single_end }
            .mix( SAMTOOLS_FASTQ_KEPT.out.other.filter { meta, _f -> meta.single_end } )
            .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, 'minimap2', reads ] } )

        if (params.save_removed_reads) {
            SAMTOOLS_FASTQ_REMOVED ( ch_bam, false )
            ch_removed = ch_removed.mix(
                SAMTOOLS_FASTQ_REMOVED.out.fastq.filter { meta, _f -> !meta.single_end }
                    .mix( SAMTOOLS_FASTQ_REMOVED.out.other.filter { meta, _f -> meta.single_end } )
            )
        }
    }

    emit:
    clean_reads = ch_current       // [ meta, [ fastq ] ]  after the last selected step (final)
    stage_reads = ch_stage_reads   // [ meta, stage, [ fastq ] ]  output of each selected step
    deacon_json = ch_deacon_json   // [ meta, json ]  (empty unless deacon ran)
    kraken2_report = ch_kraken2_rep  // [ meta, report.txt ]  (empty unless kraken2 ran)
    removed     = ch_removed       // [ meta, [ fastq ] ]  optional, --save_removed_reads
    multiqc     = ch_multiqc
}
