/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    REFERENCE_REMOVAL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    --tools picks the steps (any of deacon, minimap2, diamond, kraken2). Selected steps
    always run in this order:

    samplesheet ─> READ_QC ─> [deacon] ─> [minimap2] ─> [diamond] ─> clean reads ─> [kraken2 screen]
                   fastp      ╰─────────── REFERENCE_DEPLETE ───────╯

    SEQKIT_STATS counts reads at every stage (raw, qc, then each selected step), and
    READ_ACCOUNTING turns those counts into summary/removal_summary.tsv. MultiQC at the end.
*/

include { PREPARE_REFERENCE  } from '../subworkflows/local/prepare_reference'
include { READ_QC            } from '../subworkflows/local/read_qc'
include { REFERENCE_DEPLETE  } from '../subworkflows/local/reference_deplete'
include { TAXONOMIC_SCREEN   } from '../subworkflows/local/taxonomic_screen'
include { SEQKIT_STATS       } from '../modules/nf-core/seqkit/stats/main'
include { READ_ACCOUNTING    } from '../modules/local/read_accounting'
include { MULTIQC            } from '../modules/nf-core/multiqc/main'

workflow REFERENCE_REMOVAL {

    take:
    ch_samplesheet   // channel: [ val(meta), [ reads ] ]
    tools            // list:    selected tools, lower case

    main:
    ch_multiqc_files = channel.empty()

    //
    // Reference + indexes for the selected steps (built once, broadcast to every sample)
    //
    PREPARE_REFERENCE ( tools )

    //
    // 1. Standardised QC
    //
    READ_QC ( ch_samplesheet )
    ch_multiqc_files = ch_multiqc_files.mix( READ_QC.out.multiqc )

    //
    // 2. Reference removal: the selected steps from deacon, minimap2, diamond
    //
    REFERENCE_DEPLETE (
        READ_QC.out.reads,
        PREPARE_REFERENCE.out.deacon_index,
        PREPARE_REFERENCE.out.minimap2_ref,
        PREPARE_REFERENCE.out.diamond_db,
        tools
    )
    ch_clean_reads   = REFERENCE_DEPLETE.out.clean_reads
    ch_multiqc_files = ch_multiqc_files.mix( REFERENCE_DEPLETE.out.multiqc )

    //
    // 3. Optional Kraken2 (PlusPF) screen of the final reads
    //
    ch_kraken_report = channel.empty()
    if ('kraken2' in tools) {
        TAXONOMIC_SCREEN ( ch_clean_reads )
        ch_kraken_report = TAXONOMIC_SCREEN.out.report
        ch_multiqc_files = ch_multiqc_files.mix( TAXONOMIC_SCREEN.out.multiqc )
    }

    //
    // Read counts at every stage: raw, qc (unless --skip_qc), then each selected removal step
    //
    def removal_steps = [ 'deacon', 'minimap2', 'diamond' ]   // run order, set in REFERENCE_DEPLETE
    def stages = [ 'raw' ] + ( params.skip_qc ? [] : [ 'qc' ] ) + removal_steps.findAll { s -> s in tools }

    ch_stage_reads = ch_samplesheet.map { meta, reads -> [ meta, 'raw', reads ] }
        .mix( params.skip_qc ? channel.empty() : READ_QC.out.reads.map { meta, reads -> [ meta, 'qc', reads ] } )
        .mix( REFERENCE_DEPLETE.out.stage_reads )

    SEQKIT_STATS ( ch_stage_reads.map { meta, stage, reads -> [ meta + [ stage: stage ], reads ] } )

    ch_stats = SEQKIT_STATS.out.stats
        .map { meta, tsv -> [ meta.id, meta.stage, tsv ] }
        .groupTuple( size: stages.size() )
        .map { id, stage_names, tsvs ->
            // put each sample's stats files in pipeline order, whatever order they finished in
            def by_stage = [ stage_names, tsvs ].transpose().collectEntries { s, f -> [ (s): f ] }
            [ id, stages, stages.collect { s -> by_stage[s] } ]
        }

    //
    // Per-sample read accounting -> one summary table for the run
    //
    ch_accounting_in = ch_samplesheet
        .map { meta, _reads -> [ meta.id, meta ] }
        .join( ch_stats )
        .map { _id, meta, stage_names, tsvs -> [ meta, stage_names, tsvs ] }
        .join( ch_kraken_report, remainder: true )
        .filter { row -> row[1] != null }                   // drop kraken-only remainders (never expected)
        .map { meta, stage_names, tsvs, kraken -> [ meta, stage_names, tsvs, kraken ?: [] ] }

    READ_ACCOUNTING ( ch_accounting_in, params.reference_taxids ?: '', tools.join(',') )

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
