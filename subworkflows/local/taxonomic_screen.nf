/*
    Optional Kraken2 screen of the FINAL cleaned reads (default DB: PlusPF).

    Purpose: an independent check of removal. Any reads Kraken2 still assigns to the
    reference taxa (--reference_taxids, children included) are pulled out with
    KrakenTools and counted in the summary table, so residual reference signal is
    highlighted per sample rather than buried in a full taxonomic report.

    Same wiring as nf-core subworkflow FASTQ_EXTRACT_KRAKEN_KRAKENTOOLS, but inlined
    so extraction can be skipped when no taxids are given and the DB can be a tarball.
*/

include { UNTAR as UNTAR_KRAKEN2_DB     } from '../../../modules/nf-core/untar/main'
include { KRAKEN2_KRAKEN2               } from '../../../modules/nf-core/kraken2/kraken2/main'
include { KRAKENTOOLS_EXTRACTKRAKENREADS } from '../../../modules/nf-core/krakentools/extractkrakenreads/main'

workflow TAXONOMIC_SCREEN {

    take:
    ch_reads   // channel: [ val(meta), [ reads ] ]

    main:
    def db = file(params.kraken2_db, checkIfExists: true)
    if (db.name.endsWith('.tar.gz') || db.name.endsWith('.tgz')) {
        UNTAR_KRAKEN2_DB ( channel.of([ [ id: 'kraken2_db' ], db ]) )
        ch_db = UNTAR_KRAKEN2_DB.out.untar.map { _meta, dir -> dir }.first()
    } else {
        ch_db = channel.value(db)
    }

    def taxids     = params.reference_taxids ? params.reference_taxids.toString().tokenize(', ').join(' ') : ''
    def do_extract = taxids as boolean

    // reads, db, save_output_fastqs, save_reads_assignment
    KRAKEN2_KRAKEN2 ( ch_reads, ch_db, do_extract, do_extract )

    ch_flagged = channel.empty()
    if (do_extract) {
        // Join on meta so the assignment, fastqs and report always belong to the same sample
        ch_extract_in = KRAKEN2_KRAKEN2.out.classified_reads_assignment
            .join( KRAKEN2_KRAKEN2.out.classified_reads_fastq )
            .join( KRAKEN2_KRAKEN2.out.report )

        KRAKENTOOLS_EXTRACTKRAKENREADS (
            taxids,
            ch_extract_in.map { meta, asg, _fq, _rep -> [ meta, asg ] },
            ch_extract_in.map { meta, _asg, fq, _rep -> [ meta, fq  ] },
            ch_extract_in.map { meta, _asg, _fq, rep -> [ meta, rep ] }
        )
        ch_flagged = KRAKENTOOLS_EXTRACTKRAKENREADS.out.extracted_kraken2_reads
    }

    emit:
    report  = KRAKEN2_KRAKEN2.out.report                          // [ meta, report.txt ]
    flagged = ch_flagged                                          // [ meta, reads assigned to reference taxa ]
    multiqc = KRAKEN2_KRAKEN2.out.report.map { _meta, r -> r }
}
