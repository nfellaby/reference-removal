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
    if (!tools) {
        error("--tools must include at least one of: ${valid.join(', ')}.")
    }
    def repeated = tools.findAll { t -> tools.count(t) > 1 }.unique()
    if (repeated) {
        error("--tools lists ${repeated.join(', ')} more than once. Each step runs once, in the order listed.")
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
    def synthetic_given = params.validation_synthetic_illumina || params.validation_synthetic_ont || params.validation_synthetic_pacbio
    if (params.validate && !params.reference && !synthetic_given) {
        error("--validate simulates reads from the reference, so it needs --reference (the FASTA being removed), even when prebuilt indexes are given, or pre-made reads with --validation_synthetic_illumina / _ont / _pacbio.")
    }
    if (params.validate && ('diamond' in tools || 'kraken2' in tools)) {
        log.info("Validation: synthetic reads come from --reference. Make sure --diamond_proteins/--diamond_db and --reference_taxids describe the same organism, or diamond/kraken2 will look like they miss reads.")
    }
    if ('kraken2' in tools && !params.kraken2_db && !params.kraken2_server_host) {
        error("kraken2 requires --kraken2_db (e.g. the PlusPF database, directory or .tar.gz), or a running kraken2-server given with --kraken2_server_host (and --kraken2_server_port).")
    }
    if ('kraken2' in tools && !params.reference_taxids) {
        error("kraken2 removes reads assigned to --reference_taxids, so it needs them (e.g. --reference_taxids '12242 10710'; children are included).")
    }
}
