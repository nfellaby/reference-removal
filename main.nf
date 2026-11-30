#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nfellaby/reference-removal
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Remove reads derived from one or more reference sequences (spike-ins, internal
    controls, host) from metagenomic FASTQ data:

        QC  ->  any of: Deacon (minimizers), minimap2 (alignment), DIAMOND (blastx),
                Kraken2 (reads assigned to --reference_taxids)

    --tools picks the steps, e.g. --tools deacon,minimap2,diamond,kraken2
    --validate spikes synthetic reference reads into each sample and scores the steps

    Github : https://github.com/nfellaby/reference-removal
----------------------------------------------------------------------------------------
*/

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_reference_removal'
include { REFERENCE_REMOVAL       } from './workflows/reference_removal'
include { VALIDATION              } from './workflows/validation'

workflow {

    main:
    //
    // Validate params, parse + validate the samplesheet against assets/schema_input.json
    //
    PIPELINE_INITIALISATION (
        params.input
    )

    //
    // Run the pipeline with the steps chosen in --tools
    //
    def tools = params.tools.toString().tokenize(',').collect { t -> t.trim().toLowerCase() }.unique()

    if (params.validate) {
        // Spike synthetic reference reads into each sample, run the chosen steps, score them
        VALIDATION (
            PIPELINE_INITIALISATION.out.samplesheet,
            tools
        )
    } else {
        REFERENCE_REMOVAL (
            PIPELINE_INITIALISATION.out.samplesheet,
            tools
        )
    }
}


// workflow {
//     // Handle validation user input
//     if (!(params.validation instanceof Boolean)) {
//         exit 1, "ERROR: --validation must be true or false (got '${params.validation}')"
//     }

//     // Handle validation process if requested:
//     if (params.validation) {
//         if (!params.fasta) {
//             exit(1, "Validation requires --fasta (synthetic reference reads must be generated from sequence).")
//         }
//         def valid_read_type = ['paired', 'single', 'both']
//         if (!(params.read_type in valid_read_type)) {
//             exit 1, "ERROR: --read_type must be one of ${valid_read_type.join(', ')} (got '${params.read_type}')"
//         }
//         if ((!params.samplesheet && !params.sample_data_dir) ||
//             (params.samplesheet && params.sample_data_dir)) {
//             exit(1, "Validation requires exactly one of --samplesheet or --sample_data_dir")
//         }
//         log.info "Running reference validation with ${params.fasta}"
//         REFERENCE_VALIDATION(params.fasta, params.idx, params.samplesheet, params.sample_data_dir, params.read_type)

//     } else { // Handle standard reference removal
//         if ((!params.fasta && !params.idx) || (params.fasta && params.idx)) {
//             exit(1, "Reference removal requires exactly one of --fasta or --idx")
//         }
//         if ((!params.samplesheet && !params.sample_data_dir) ||
//             (params.samplesheet && params.sample_data_dir)) {
//             exit(1, "Reference removal requires exactly one of --samplesheet or --sample_data_dir")
//         }
//         log.info "Running reference removal with ${params.fasta ?: params.idx}"
//         log.info "Note: --read_type is not used for plain reference removal -- single-end and paired-end samples are both auto-detected and processed regardless of what it's set to."
//         REFERENCE_REMOVAL(params.fasta, params.idx, params.samplesheet, params.sample_data_dir)
//     }
// }