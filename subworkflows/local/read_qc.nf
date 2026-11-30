/*
    Standardised read QC: fastp for every platform, matching mSCAPE/Scylla preprocessing
    (artic-network/scylla modules/preprocess.nf, commit 45741e1).

        illumina (SE or PE)  ->  fastp defaults + --low_complexity_filter
        ont / pacbio         ->  fastp --disable_adapter_trimming --low_complexity_filter
                                       --qualified_quality_phred 10

    Arguments come from --fastp_short_args / --fastp_long_args (conf/modules.config), so
    every sample in a run, and every run, gets the same filtering.
*/

include { FASTP } from '../../../modules/nf-core/fastp/main'

workflow READ_QC {

    take:
    ch_reads   // channel: [ val(meta), [ reads ] ]

    main:
    ch_multiqc = channel.empty()

    if (params.skip_qc) {
        ch_qc_reads = ch_reads
    } else {
        // fastp: [ meta, reads, adapter_fasta ], discard_trimmed_pass, save_trimmed_fail, save_merged
        FASTP (
            ch_reads.map { meta, reads ->
                [ meta, reads, (params.adapter_fasta && !meta.long_read) ? file(params.adapter_fasta) : [] ]
            },
            false,
            params.save_qc_failed_reads,
            false
        )

        ch_qc_reads = FASTP.out.reads.map { meta, reads -> [ meta, [ reads ].flatten() ] }
        ch_multiqc  = ch_multiqc.mix( FASTP.out.json.map { _meta, json -> json } )
    }

    emit:
    reads   = ch_qc_reads   // channel: [ val(meta), [ reads ] ]
    multiqc = ch_multiqc    // channel: [ path ]
}