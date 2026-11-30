/*
    Pipeline initialisation: parameter validation and samplesheet parsing.

    Emits one item per sample:
        [ meta, reads ]
        meta  = [ id, platform, single_end, long_read ]
        reads = [ fastq_1 ]              (single-end)
                [ fastq_1, fastq_2 ]     (paired-end)
*/

include { UTILS_NFSCHEMA_PLUGIN } from '../../nf-core/utils_nfschema_plugin'
include { samplesheetToList     } from 'plugin/nf-schema'

workflow PIPELINE_INITIALISATION {

    take:
    input   // string: path to samplesheet

    main:

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        params.validate_params,
        null,       // use nextflow_schema.json
        params.help,
        false,      // help_full
        false,      // show_hidden
        '',
        '',
        'nextflow run nfellaby/reference-removal -profile docker --input samplesheet.csv --reference ref.fasta --outdir results',
        null
    )

    validateInputParameters()

    ch_samplesheet = channel
        .fromList( samplesheetToList(input, "${projectDir}/assets/schema_input.json") )
        .map { sample, platform, fastq_1, fastq_2 ->
            def single_end = !fastq_2
            def long_read  = platform in ['ont', 'pacbio']
            if (long_read && !single_end) {
                error("Sample '${sample}': long-read platform '${platform}' cannot have a fastq_2.")
            }
            def meta = [ id: sample, platform: platform, single_end: single_end, long_read: long_read ]
            [ meta, single_end ? [ fastq_1 ] : [ fastq_1, fastq_2 ] ]
        }

    // Fail early on duplicate sample IDs (multi-lane merging is out of scope for v1)
    ch_samplesheet
        .map { meta, _reads -> meta.id }
        .toList()
        .subscribe { ids ->
            def dups = ids.countBy { id -> id }.findAll { _id, n -> n > 1 }.keySet()
            if (dups) { error("Duplicate sample IDs in samplesheet: ${dups.join(', ')}") }
        }

    emit:
    samplesheet = ch_samplesheet   // channel: [ val(meta), [ reads ] ]
}

//
// Cross-parameter checks that the JSON schema cannot express
//
def validateInputParameters() {
    if (!params.reference && !params.deacon_index) {
        error("Supply --reference (FASTA, comma-separated list, or glob) and/or --deacon_index.")
    }
    if (!params.reference && !params.skip_alignment && !params.minimap2_index) {
        error("Alignment-based removal needs --reference or --minimap2_index (or --skip_alignment).")
    }
    if (params.run_kraken2 && !params.kraken2_db) {
        error("--run_kraken2 requires --kraken2_db (e.g. the PlusPF database, directory or .tar.gz).")
    }
    if (params.run_kraken2 && !params.reference_taxids) {
        log.warn("--run_kraken2 without --reference_taxids: Kraken2 will run, but no reads will be flagged as reference-associated.")
    }
}
