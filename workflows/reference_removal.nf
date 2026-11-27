/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    REFERENCE_REMOVAL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    samplesheet ─┬─> SEQKIT_STATS (raw)
                 └─> READ_QC ──> REFERENCE_DEPLETE ──┬─> clean reads ──> SEQKIT_STATS (clean)
                     fastp           Deacon + minimap2  │                └─> TAXONOMIC_SCREEN (opt.)
                                                     └─> removed reads (opt.)
                 all ──> READ_ACCOUNTING ──> removal_summary.tsv ;  MULTIQC
*/

include { PREPARE_REFERENCE  } from '../subworkflows/local/prepare_reference'
include { READ_QC            } from '../subworkflows/local/read_qc'
include { REFERENCE_DEPLETE  } from '../subworkflows/local/reference_deplete'
include { TAXONOMIC_SCREEN   } from '../subworkflows/local/taxonomic_screen'
include { SEQKIT_STATS as SEQKIT_STATS_RAW   } from '../modules/nf-core/seqkit/stats/main'
include { SEQKIT_STATS as SEQKIT_STATS_CLEAN } from '../modules/nf-core/seqkit/stats/main'
include { READ_ACCOUNTING    } from '../modules/local/read_accounting/main'
include { MULTIQC            } from '../modules/nf-core/multiqc/main'


workflow REFERENCE_REMOVAL {

    take:
    ch_samplesheet   // channel: [ val(meta), [ reads ] ]

    main:
    ch_multiqc_files = channel.empty()

    //
    // Reference + indexes (built once, broadcast to every sample)
    //
    PREPARE_REFERENCE ()

    //
    // 1. Standardised QC
    //
    SEQKIT_STATS_RAW ( ch_samplesheet )
    READ_QC ( ch_samplesheet )
    ch_multiqc_files = ch_multiqc_files.mix( READ_QC.out.multiqc )

    //
    // 2 + 3. Deacon depletion, then alignment-based removal
    //
    REFERENCE_DEPLETE (
        READ_QC.out.reads,
        PREPARE_REFERENCE.out.deacon_index,
        PREPARE_REFERENCE.out.minimap2_ref
    )
    ch_clean_reads   = REFERENCE_DEPLETE.out.clean_reads
    ch_multiqc_files = ch_multiqc_files.mix( REFERENCE_DEPLETE.out.multiqc )

    SEQKIT_STATS_CLEAN ( ch_clean_reads )

    //
    // 4. Optional Kraken2 (PlusPF) screen of the final reads
    //
    ch_kraken_report = channel.empty()
    if (params.run_kraken2) {
        TAXONOMIC_SCREEN ( ch_clean_reads )
        ch_kraken_report = TAXONOMIC_SCREEN.out.report
        ch_multiqc_files = ch_multiqc_files.mix( TAXONOMIC_SCREEN.out.multiqc )
    }

    //
    // Per-sample read accounting -> one summary table for the run
    //
    ch_accounting_in = SEQKIT_STATS_RAW.out.stats
        .join( SEQKIT_STATS_CLEAN.out.stats )
        .join( REFERENCE_DEPLETE.out.deacon_json )
        .join( ch_kraken_report, remainder: true )
        .filter { row -> row[1] != null }                   // drop kraken-only remainders (never expected)
        .map { meta, raw, clean, deacon, kraken -> [ meta, raw, clean, deacon, kraken ?: [] ] }

    READ_ACCOUNTING ( ch_accounting_in, params.reference_taxids ?: '' )

    READ_ACCOUNTING.out.tsv
        .map { _meta, tsv -> tsv }
        .collectFile(
            name: 'removal_summary.tsv',
            keepHeader: true,
            skip: 1,
            sort: true,
            storeDir: "${params.outdir}/summary"
        )

    //
    // MultiQC: fastp, kraken2
    //
    if (!params.skip_multiqc) {
        MULTIQC (
            ch_multiqc_files
                .collect()
                .map { files -> [ [ id: 'multiqc' ], files, [], [], [], [] ] }
        )
    }

    emit:
    clean_reads = ch_clean_reads
}