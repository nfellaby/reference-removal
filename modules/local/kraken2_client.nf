/*
    Classify reads with a kraken2-server that is already running (--kraken2_server_host /
    --kraken2_server_port), instead of loading a Kraken2 database in every task. This is the
    nanoporetech kraken2-server client that Scylla uses; there is no nf-core module for it.

    kraken2_client takes one sequence file, so paired-end mates are sent together with their
    read ids suffixed, and kraken2_client_tidy.py rebuilds one line per pair (removed if
    EITHER mate is assigned to the reference) and cleans the report for KrakenTools.

    Outputs match KRAKEN2_KRAKEN2's, so the KrakenTools split downstream is unchanged.
    The server's own settings (database, confidence) apply; --kraken2_confidence does not.
*/
process KRAKEN2_CLIENT {
    tag "$meta.id"
    label 'process_single'
    label 'error_retry'

    conda "nanoporetech::kraken2-server=0.1.7 conda-forge::python=3.10"
    // The image Scylla runs kraken2_client from (kraken2-server + python)
    container 'community.wave.seqera.io/library/scylla:f985552b50809401'
    // Docker needs the host network to reach a server on the host; Singularity shares it already
    containerOptions { workflow.containerEngine == 'docker' ? '--network host' : '' }

    input:
    tuple val(meta), path(reads)
    val host
    val port
    val taxids

    output:
    tuple val(meta), path("${prefix}.kraken2.classifiedreads.txt"), emit: classified_reads_assignment
    tuple val(meta), path("${prefix}.kraken2.report.txt"),          emit: report
    tuple val("${task.process}"), val('kraken2-server'), val('0.1.7'), emit: versions_kraken2_server, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def fq = [ reads ].flatten()
    // Paired: suffix each mate's read id (first header word) so both can go in one stream
    def query = meta.single_end ? "${fq[0]}" : 'query.fastq.gz'
    def tag_awk = 'NR % 4 == 1 { n = index(\$0, " "); if (n == 0) n = length(\$0) + 1; \$0 = substr(\$0, 1, n - 1) s substr(\$0, n) } { print }'
    def make_query = meta.single_end ? '' : """
    ( gzip -cdf ${fq[0]} | awk -v s=__k2mate1 '${tag_awk}'
      gzip -cdf ${fq[1]} | awk -v s=__k2mate2 '${tag_awk}' ) | gzip -1 > query.fastq.gz
    """
    """
    ${make_query}
    kraken2_client \\
        --host-ip ${host} \\
        --port ${port} \\
        --report raw_report.txt \\
        --sequence ${query} \\
        > raw_assignments.txt

    kraken2_client_tidy.py \\
        --assignments raw_assignments.txt \\
        --report raw_report.txt \\
        --taxids '${taxids}' \\
        ${meta.single_end ? '' : '--paired'} \\
        --out-assignments ${prefix}.kraken2.classifiedreads.txt \\
        --out-report ${prefix}.kraken2.report.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.kraken2.classifiedreads.txt
    touch ${prefix}.kraken2.report.txt
    """
}
