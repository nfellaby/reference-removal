/*
    Reference removal, built from the steps the user picks with --tools, run in the order
    --tools lists them (default deacon,minimap2). Each step is one REMOVAL_STEP
    (removal_step.nf); positions 1-4 are aliased copies chained here:

        reads ─> STEP_1 (tools[0]) ─> STEP_2 (tools[1]) ─> STEP_3 ─> STEP_4 ─> clean reads

    e.g. --tools deacon,diamond,kraken2,minimap2 runs alignment last; --tools minimap2,deacon
    aligns first. Each tool may appear once.

    Every step's output is also emitted on `stage_reads` as [ meta, stage, reads ], so the
    workflow can count reads after each step for the summary table.
*/

include { REMOVAL_STEP as STEP_1 } from './removal_step'
include { REMOVAL_STEP as STEP_2 } from './removal_step'
include { REMOVAL_STEP as STEP_3 } from './removal_step'
include { REMOVAL_STEP as STEP_4 } from './removal_step'

workflow REFERENCE_DEPLETE {

    take:
    ch_reads          // channel: [ val(meta), [ reads ] ]
    ch_deacon_index   // value:   [ val(meta), idx ]          (empty unless deacon is selected)
    ch_minimap2_ref   // value:   [ val(meta), fasta | mmi ]  (empty unless minimap2 is selected)
    ch_diamond_db     // value:   [ val(meta), dmnd ]         (empty unless diamond is selected)
    tools             // list:    selected tools, lower case, in run order

    main:
    ch_current     = ch_reads
    ch_stage_reads = channel.empty()
    ch_removed     = channel.empty()
    ch_deacon_json = channel.empty()
    ch_kraken2_rep = channel.empty()
    ch_multiqc     = channel.empty()

    if (tools.size() >= 1) {
        STEP_1 ( ch_current, tools[0], ch_deacon_index, ch_minimap2_ref, ch_diamond_db )
        ch_current     = STEP_1.out.reads
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, tools[0], reads ] } )
        ch_removed     = ch_removed.mix( STEP_1.out.removed )
        ch_deacon_json = ch_deacon_json.mix( STEP_1.out.deacon_json )
        ch_kraken2_rep = ch_kraken2_rep.mix( STEP_1.out.kraken2_report )
        ch_multiqc     = ch_multiqc.mix( STEP_1.out.multiqc )
    }

    if (tools.size() >= 2) {
        STEP_2 ( ch_current, tools[1], ch_deacon_index, ch_minimap2_ref, ch_diamond_db )
        ch_current     = STEP_2.out.reads
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, tools[1], reads ] } )
        ch_removed     = ch_removed.mix( STEP_2.out.removed )
        ch_deacon_json = ch_deacon_json.mix( STEP_2.out.deacon_json )
        ch_kraken2_rep = ch_kraken2_rep.mix( STEP_2.out.kraken2_report )
        ch_multiqc     = ch_multiqc.mix( STEP_2.out.multiqc )
    }

    if (tools.size() >= 3) {
        STEP_3 ( ch_current, tools[2], ch_deacon_index, ch_minimap2_ref, ch_diamond_db )
        ch_current     = STEP_3.out.reads
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, tools[2], reads ] } )
        ch_removed     = ch_removed.mix( STEP_3.out.removed )
        ch_deacon_json = ch_deacon_json.mix( STEP_3.out.deacon_json )
        ch_kraken2_rep = ch_kraken2_rep.mix( STEP_3.out.kraken2_report )
        ch_multiqc     = ch_multiqc.mix( STEP_3.out.multiqc )
    }

    if (tools.size() >= 4) {
        STEP_4 ( ch_current, tools[3], ch_deacon_index, ch_minimap2_ref, ch_diamond_db )
        ch_current     = STEP_4.out.reads
        ch_stage_reads = ch_stage_reads.mix( ch_current.map { meta, reads -> [ meta, tools[3], reads ] } )
        ch_removed     = ch_removed.mix( STEP_4.out.removed )
        ch_deacon_json = ch_deacon_json.mix( STEP_4.out.deacon_json )
        ch_kraken2_rep = ch_kraken2_rep.mix( STEP_4.out.kraken2_report )
        ch_multiqc     = ch_multiqc.mix( STEP_4.out.multiqc )
    }

    emit:
    clean_reads    = ch_current       // [ meta, [ fastq ] ]  after the last step (final)
    stage_reads    = ch_stage_reads   // [ meta, stage, [ fastq ] ]  output of each step
    deacon_json    = ch_deacon_json   // [ meta, json ]  (empty unless deacon ran)
    kraken2_report = ch_kraken2_rep   // [ meta, report.txt ]  (empty unless kraken2 ran)
    removed        = ch_removed       // [ meta, [ fastq ] ]  optional, --save_removed_reads
    multiqc        = ch_multiqc
}
