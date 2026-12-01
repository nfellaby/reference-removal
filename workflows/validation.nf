/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATION  (--validate)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    Measures how well the chosen --tools remove the reference, on the user's own samples:

    reference FASTA ─> simulate reads ─┐   illumina: WGSIM (nf-core), SE uses read 1 only
                       (or reuse reads │   from --validation_synthetic_<platform>)
                       once per        │   ont / pacbio: PBSIM3 or Badread (local, --validation_simulator)
                       platform        │
    sample (background) ───────────────┴─> VALIDATION_SPIKE (synthetic names get SYNREF_)
        ─> REFERENCE_REMOVAL (QC + the chosen steps, exactly as a normal run)
        ─> VALIDATION_COUNT  synthetic vs background reads at every stage
        ─> VALIDATION_SUMMARY  TP / FP / TN / FN, sensitivity, specificity... per step and overall
        ─> validation/validation_metrics.tsv

    Truth: synthetic reads should be removed (positives); background reads should be kept
    (negatives). Any reference reads already in the background sample therefore count as
    false positives when removed, so use a sample known to be free of the reference.
*/

include { FIND_CONCATENATE as CONCAT_VALIDATION_REF } from '../modules/nf-core/find/concatenate/main'
include { WGSIM                                     } from '../modules/nf-core/wgsim/main'
include { PBSIM3_SIMULATE                           } from '../modules/local/pbsim3_simulate'
include { BADREAD_SIMULATE                          } from '../modules/local/badread_simulate'
include { VALIDATION_SPIKE                          } from '../modules/local/validation_spike'
include { VALIDATION_COUNT                          } from '../modules/local/validation_count'
include { VALIDATION_SUMMARY                        } from '../modules/local/validation_summary'
include { REFERENCE_REMOVAL                         } from './reference_removal'

workflow VALIDATION {

    take:
    ch_samplesheet   // channel: [ val(meta), [ reads ] ]  background samples
    tools            // list:    selected tools, lower case

    main:
    //
    // Pre-made synthetic reads per platform (--validation_synthetic_illumina / _ont / _pacbio),
    // e.g. the untagged reads a previous run published to validation/synthetic_reads/.
    // Illumina takes 'R1,R2' (single-end samples use R1); ONT and PacBio take one file.
    // Platforms without them are simulated from --reference as usual.
    //
    def given = [
        illumina: params.validation_synthetic_illumina,
        ont:      params.validation_synthetic_ont,
        pacbio:   params.validation_synthetic_pacbio,
    ].findAll { _platform, v -> v }
        .collectEntries { platform, v -> [ (platform): v.toString().tokenize(',').collect { f -> file(f.trim(), checkIfExists: true) } ] }

    ch_samples = ch_samplesheet.branch { meta, _reads ->
        provided:  meta.platform in given
        simulated: true
    }

    ch_provided = ch_samples.provided.map { meta, _reads ->
        def fqs = given[meta.platform]
        if (meta.long_read && fqs.size() != 1) {
            error("--validation_synthetic_${meta.platform}: give one FASTQ, got ${fqs.size()}.")
        }
        if (!meta.long_read && !meta.single_end && fqs.size() != 2) {
            error("Sample '${meta.id}' is paired-end, so --validation_synthetic_illumina needs 'R1,R2' (two FASTQs), got ${fqs.size()}.")
        }
        [ meta, meta.single_end ? [ fqs[0] ] : fqs ]
    }

    //
    // Reference to simulate from: the same --reference FASTA(s) the nucleotide steps use
    //
    if (params.reference) {
        def fastas = params.reference.toString().tokenize(',')
            .collectMany { pattern -> files(pattern.trim(), checkIfExists: true) }
            .sort { f -> f.name }
        if (fastas.size() == 1) {
            ch_ref = channel.value( fastas[0] )
        } else {
            CONCAT_VALIDATION_REF ( channel.of([ [ id: 'validation_reference' ], fastas ]) )
            ch_ref = CONCAT_VALIDATION_REF.out.file_out.map { _meta, f -> f }.first()
        }
    } else {
        ch_ref = channel.empty()
        ch_samples.simulated.map { meta, _reads ->
            error("Sample '${meta.id}' (${meta.platform}) has no --validation_synthetic_${meta.platform} reads to reuse, so they must be simulated from --reference, which is not set.")
        }
    }

    //
    // Simulate once per platform and share the reads across that platform's samples.
    // Illumina is always simulated as pairs; single-end samples use read 1 (VALIDATION_SPIKE).
    // meta.id is the platform, so the reads are published to validation/synthetic_reads/<platform>/.
    //
    ch_sim_in = ch_samples.simulated
        .map { meta, _reads -> meta.platform }
        .unique()
        .combine( ch_ref )
        .map { platform, ref ->
            [ [ id: platform, platform: platform, long_read: platform in [ 'ont', 'pacbio' ], single_end: false ], ref ]
        }
        .branch { meta, _ref ->
            short_reads: !meta.long_read
            long_reads:  true
        }

    WGSIM ( ch_sim_in.short_reads )
    if (params.validation_simulator == 'badread') {
        BADREAD_SIMULATE ( ch_sim_in.long_reads, params.validation_spike_reads )
        ch_long_synthetic = BADREAD_SIMULATE.out.fastq
    } else {
        PBSIM3_SIMULATE ( ch_sim_in.long_reads, params.validation_spike_reads )
        ch_long_synthetic = PBSIM3_SIMULATE.out.fastq
    }

    ch_by_platform = WGSIM.out.fastq
        .map { meta, fq -> [ meta.platform, [ fq ].flatten().sort { f -> f.name } ] }
        .mix( ch_long_synthetic.map { meta, fq -> [ meta.platform, [ fq ] ] } )

    ch_synthetic = ch_samples.simulated
        .map { meta, _reads -> [ meta.platform, meta ] }
        .combine( ch_by_platform, by: 0 )
        .map { _platform, meta, fq -> [ meta, fq ] }
        .mix( ch_provided )

    //
    // Spike into the background sample. The spiked sample keeps the background's metadata
    // (platform, layout) under a new id, so it runs through exactly the same steps.
    //
    VALIDATION_SPIKE ( ch_samplesheet.join( ch_synthetic ) )

    ch_spiked = VALIDATION_SPIKE.out.reads.map { meta, reads ->
        [ meta + [ id: "${meta.id}_spiked", background: meta.id ], [ reads ].flatten().sort { f -> f.name } ]
    }

    //
    // Run the normal pipeline on the spiked samples
    //
    REFERENCE_REMOVAL ( ch_spiked, tools )

    //
    // Synthetic vs background counts at every stage, then metrics per sample
    //
    def removal_steps = [ 'deacon', 'minimap2', 'diamond', 'kraken2' ]
    def stages = [ 'raw' ] + ( params.skip_qc ? [] : [ 'qc' ] ) + removal_steps.findAll { s -> s in tools }

    VALIDATION_COUNT (
        REFERENCE_REMOVAL.out.stage_reads.map { meta, stage, reads -> [ meta + [ stage: stage ], reads ] }
    )

    ch_counts = VALIDATION_COUNT.out.counts
        .map { meta, tsv, names -> [ meta.id, meta.stage, tsv, names ] }
        .groupTuple( size: stages.size() )
        .map { id, stage_names, tsvs, names ->
            // pipeline order, whatever order the counts finished in
            def by_stage = [ stage_names, tsvs, names ].transpose().collectEntries { s, t, n -> [ (s): [ t, n ] ] }
            [ id, stages, stages.collect { s -> by_stage[s][0] }, by_stage[stages[-1]][1] ]
        }

    ch_summary_in = ch_spiked
        .map { meta, _reads -> [ meta.id, meta ] }
        .join( ch_counts )
        .map { _id, meta, stage_names, tsvs, final_names -> [ meta, stage_names, tsvs, final_names ] }

    VALIDATION_SUMMARY ( ch_summary_in, tools.join(',') )

    VALIDATION_SUMMARY.out.tsv
        .map { _meta, tsv -> tsv }
        .collectFile(
            name: 'validation_metrics.tsv',
            keepHeader: true,
            skip: 1,
            sort: true,
            storeDir: "${params.outdir}/validation"
        )

    emit:
    metrics = VALIDATION_SUMMARY.out.tsv
}
