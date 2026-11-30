/*
    Pipeline initialisation: parameter validation and samplesheet parsing.

    Emits one item per sample:
        [ meta, reads ]
        meta  = [ id, platform, single_end, long_read ]
        reads = [ fastq_1 ]              (single-end)
                [ fastq_1, fastq_2 ]     (paired-end)
*/

include { UTILS_NFSCHEMA_PLUGIN } from '../nf-core/utils_nfschema_plugin'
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
    def valid = [ 'deacon', 'minimap2', 'diamond', 'kraken2' ]
    def tools = params.tools.toString().tokenize(',').collect { t -> t.trim().toLowerCase() }
    def unknown = tools.findAll { t -> !(t in valid) }
    if (unknown) {
        error("Unknown --tools value(s): ${unknown.join(', ')}. Choose from: ${valid.join(', ')}.")
    }
    if (!tools.any { t -> t in [ 'deacon', 'minimap2', 'diamond' ] }) {
        if ('kraken2' in tools) {
            log.warn("--tools has only kraken2: reads are QC'd and screened, but nothing is removed. Add deacon, minimap2 and/or diamond to remove reference reads.")
        } else {
            error("--tools must include at least one of: ${valid.join(', ')}.")
        }
    }
    if ('deacon' in tools && !params.reference && !params.deacon_index) {
        error("deacon needs --reference (FASTA, comma-separated list, or glob) or --deacon_index.")
    }
    if ('minimap2' in tools && !params.reference && !params.minimap2_index) {
        error("minimap2 needs --reference or --minimap2_index.")
    }
    if ('diamond' in tools && !params.diamond_db && !params.diamond_proteins) {
        error("diamond needs --diamond_db (.dmnd) or --diamond_proteins (protein FASTA of the reference).")
    }
    if ('kraken2' in tools && !params.kraken2_db) {
        error("kraken2 requires --kraken2_db (e.g. the PlusPF database, directory or .tar.gz).")
    }
    if ('kraken2' in tools && !params.reference_taxids) {
        log.warn("kraken2 without --reference_taxids: Kraken2 will run, but no reads will be flagged as reference-associated.")
    }
}
