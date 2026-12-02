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
include { VALIDATION_ACCURACY                       } from '../modules/local/validation_accuracy'
include { VALIDATION_ACCURACY_MQC                   } from '../modules/local/validation_accuracy_mqc'
include { MULTIQC as MULTIQC_VALIDATION             } from '../modules/nf-core/multiqc/main'
include { FIND_CONCATENATE as CONCAT_SWEEP_READS    } from '../modules/nf-core/find/concatenate/main'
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
    // --validation_accuracy_sweep (e.g. '0.85,0.90,0.95,0.98,0.99') simulates once per accuracy
    // level instead, splitting --validation_spike_reads evenly, so every accuracy bin of
    // validation_by_accuracy.tsv gets reads. The levels are then combined per platform.
    //
    def levels = params.validation_accuracy_sweep
        ? params.validation_accuracy_sweep.toString().tokenize(', ').collect { v -> v as BigDecimal }
        : [ null ]
    def n_per_level = Math.max(1, (params.validation_spike_reads as int).intdiv(levels.size()))

    ch_sim_in = ch_samples.simulated
        .map { meta, _reads -> meta.platform }
        .unique()
        .combine( ch_ref )
        .flatMap { platform, ref ->
            levels.collect { acc ->
                [ [ id: acc == null ? platform : "${platform}_acc${acc}", platform: platform, accuracy: acc, n_reads: n_per_level,
                    long_read: platform in [ 'ont', 'pacbio' ], single_end: false ], ref ]
            }
        }
        .branch { meta, _ref ->
            short_reads: !meta.long_read
            long_reads:  true
        }

    ch_maf = channel.empty()   // PBSIM3 alignments, for the true identity of its reads

    WGSIM ( ch_sim_in.short_reads )
    if (params.validation_simulator == 'badread') {
        BADREAD_SIMULATE ( ch_sim_in.long_reads, n_per_level )
        ch_long_synthetic = BADREAD_SIMULATE.out.fastq
    } else {
        PBSIM3_SIMULATE ( ch_sim_in.long_reads, n_per_level )
        ch_long_synthetic = PBSIM3_SIMULATE.out.fastq
        ch_maf            = ch_maf.mix( PBSIM3_SIMULATE.out.maf )
    }

    // [ platform, [ R1, R2 ] | [ reads ] ] per accuracy level
    ch_level_reads = WGSIM.out.fastq
        .map { meta, fq -> [ meta.platform, [ fq ].flatten().sort { f -> f.name } ] }
        .mix( ch_long_synthetic.map { meta, fq -> [ meta.platform, [ fq ] ] } )

    if (levels.size() > 1) {
        // One file per platform (and mate): the levels' reads concatenated
        ch_concat_in = ch_level_reads
            .groupTuple( size: levels.size() )
            .flatMap { platform, per_level ->
                def n_files = per_level[0].size()
                (0..<n_files).collect { i ->
                    [ [ id: platform, platform: platform, mate: n_files > 1 ? i + 1 : null,
                        gz: per_level[0][i].name.endsWith('.gz') ], per_level.collect { fqs -> fqs[i] } ]
                }
            }
        CONCAT_SWEEP_READS ( ch_concat_in )
        ch_by_platform = CONCAT_SWEEP_READS.out.file_out
            .map { meta, f -> [ meta.platform, f ] }
            .groupTuple()
            .map { platform, fs -> [ platform, fs.sort { f -> f.name } ] }
    } else {
        ch_by_platform = ch_level_reads
    }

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
    def stages = [ 'raw' ] + ( params.skip_qc ? [] : [ 'qc' ] ) + tools   // removal steps in the order they ran (--tools order)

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


    //
    // Metrics by read accuracy: the reads entering removal (with their qualities and headers),
    // the read ids left after each step, and PBSIM3 alignments for true identity
    //
    def entry_stage = params.skip_qc ? 'raw' : 'qc'

    ch_ids = VALIDATION_COUNT.out.ids
        .map { meta, ids -> [ meta.id, meta.stage, ids ] }
        .groupTuple( size: stages.size() )
        .map { id, stage_names, files ->
            def by_stage = [ stage_names, files ].transpose().collectEntries { s, f -> [ (s): f ] }
            def run = stages.subList( stages.indexOf(entry_stage), stages.size() )
            [ id, run, run.collect { s -> by_stage[s] } ]
        }

    ch_entry = REFERENCE_REMOVAL.out.stage_reads
        .filter { _meta, stage, _reads -> stage == entry_stage }
        .map { meta, _stage, reads -> [ meta.id, reads ] }

    // [ platform, [ maf.gz, ... ] ] for every platform in the run (empty list without PBSIM3)
    ch_maf_by_platform = ch_samplesheet
        .map { meta, _reads -> [ meta.platform, [] ] }
        .unique()
        .mix( ch_maf.map { meta, f -> [ meta.platform, [ f ] ] } )
        .groupTuple()
        .map { platform, fs -> [ platform, fs.flatten() ] }

    ch_accuracy_in = ch_spiked
        .map { meta, _reads -> [ meta.id, meta ] }
        .join( ch_entry )
        .join( ch_ids )
        .map { _id, meta, entry, run, ids -> [ meta.platform, meta, entry, run, ids ] }
        .combine( ch_maf_by_platform, by: 0 )
        .map { _platform, meta, entry, run, ids, mafs ->
            // pre-made reads carry no PBSIM3 alignments
            [ meta, entry, run, ids, ( meta.platform in given ) ? [] : mafs ]
        }

    VALIDATION_ACCURACY ( ch_accuracy_in, tools.join(','), params.validation_accuracy_bins )

    ch_by_accuracy = VALIDATION_ACCURACY.out.tsv
        .map { _meta, tsv -> tsv }
        .collectFile( name: 'validation_by_accuracy.tsv', keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/validation" )

    VALIDATION_ACCURACY.out.group_quality
        .map { _meta, tsv -> tsv }
        .collectFile( name: 'validation_group_quality.tsv', keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/validation" )

    ch_comparison = VALIDATION_ACCURACY.out.comparison
        .map { _meta, tsv -> tsv }
        .collectFile( name: 'validation_fp_fn_comparison.tsv', keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/validation" )

    ch_distributions = VALIDATION_ACCURACY.out.distributions
        .map { _meta, tsv -> tsv }
        .collectFile( name: 'validation_distributions.tsv', keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/validation" )

    //
    // MultiQC report: accuracy curves, then the false negatives / false positives: validation/multiqc/
    //
    if (!params.skip_multiqc) {
        VALIDATION_ACCURACY_MQC ( ch_by_accuracy, ch_comparison, ch_distributions )
        MULTIQC_VALIDATION (
            VALIDATION_ACCURACY_MQC.out.mqc
                .collect()
                .map { files -> [ [ id: 'validation_multiqc' ], files, [], [], [], [] ] }
        )
    }

    emit:
    metrics = VALIDATION_SUMMARY.out.tsv
}
