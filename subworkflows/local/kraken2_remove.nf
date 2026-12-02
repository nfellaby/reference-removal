/*
    Kraken2 removal step (default DB: PlusPF).

    Kraken2 classifies every read, either locally against --kraken2_db (KRAKEN2_KRAKEN2), or
    through a kraken2-server that is already running, at --kraken2_server_host and
    --kraken2_server_port (KRAKEN2_CLIENT). KrakenTools then splits the reads on --reference_taxids
    (children included):

        KRAKENTOOLS_KEPT     --exclude  -> every read NOT assigned to the reference taxa,
                                           unclassified reads included (kept)
        KRAKENTOOLS_REMOVED             -> reads assigned to the reference taxa
                                           (optional record, --save_removed_reads)

    Kraken2 classifies a pair as one fragment, so both mates are kept or removed together,
    the same rule as the other removal steps.

    The Kraken2 report describes the reads ENTERING this step, so its reference counts show
    what the earlier steps left behind; the summary table flags that per sample.
*/

include { UNTAR as UNTAR_KRAKEN2_DB                                 } from '../../modules/nf-core/untar/main'
include { KRAKEN2_KRAKEN2                                           } from '../../modules/nf-core/kraken2/kraken2/main'
include { KRAKEN2_CLIENT                                            } from '../../modules/local/kraken2_client'
include { KRAKENTOOLS_EXTRACTKRAKENREADS as KRAKENTOOLS_KEPT        } from '../../modules/nf-core/krakentools/extractkrakenreads/main'
include { KRAKENTOOLS_EXTRACTKRAKENREADS as KRAKENTOOLS_REMOVED     } from '../../modules/nf-core/krakentools/extractkrakenreads/main'

workflow KRAKEN2_REMOVE {

    take:
    ch_reads   // channel: [ val(meta), [ reads ] ]

    main:
    def taxids = params.reference_taxids.toString().tokenize(', ').join(' ')

    if (params.kraken2_server_host) {
        // Classify through the running kraken2-server: no database is loaded here
        KRAKEN2_CLIENT ( ch_reads, params.kraken2_server_host, params.kraken2_server_port, taxids )
        ch_assignments = KRAKEN2_CLIENT.out.classified_reads_assignment
        ch_k2_report   = KRAKEN2_CLIENT.out.report
    } else {
        def db = file(params.kraken2_db, checkIfExists: true)
        if (db.name.endsWith('.tar.gz') || db.name.endsWith('.tgz')) {
            UNTAR_KRAKEN2_DB ( channel.of([ [ id: 'kraken2_db' ], db ]) )
            ch_db = UNTAR_KRAKEN2_DB.out.untar.map { _meta, dir -> dir }.first()
        } else {
            ch_db = channel.value(db)
        }
        // reads, db, save_output_fastqs, save_reads_assignment (per-read assignments drive the split)
        KRAKEN2_KRAKEN2 ( ch_reads, ch_db, false, true )
        ch_assignments = KRAKEN2_KRAKEN2.out.classified_reads_assignment
        ch_k2_report   = KRAKEN2_KRAKEN2.out.report
    }

    // Join on meta so the assignments, reads and report always belong to the same sample
    ch_extract_in = ch_assignments
        .join( ch_reads )
        .join( ch_k2_report )

    ch_asg    = ch_extract_in.map { meta, asg, _fq, _rep -> [ meta, asg ] }
    ch_fq     = ch_extract_in.map { meta, _asg, fq, _rep -> [ meta, meta.single_end ? fq[0] : fq ] }
    ch_report = ch_extract_in.map { meta, _asg, _fq, rep -> [ meta, rep ] }

    KRAKENTOOLS_KEPT ( taxids, ch_asg, ch_fq, ch_report )
    ch_clean = KRAKENTOOLS_KEPT.out.extracted_kraken2_reads
        .map { meta, reads -> [ meta, [ reads ].flatten().sort { f -> f.name } ] }

    ch_removed = channel.empty()
    if (params.save_removed_reads) {
        KRAKENTOOLS_REMOVED ( taxids, ch_asg, ch_fq, ch_report )
        ch_removed = KRAKENTOOLS_REMOVED.out.extracted_kraken2_reads
    }

    emit:
    clean_reads = ch_clean                                        // [ meta, [ fastq ] ]  reads not assigned to the reference taxa
    removed     = ch_removed                                      // [ meta, [ fastq ] ]  optional
    report      = ch_k2_report                                    // [ meta, report.txt ]
    multiqc     = ch_k2_report.map { _meta, r -> r }
}
