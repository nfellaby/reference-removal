/*
    Simulate long reads from the reference with Badread (validation mode, ONT and PacBio),
    the alternative to PBSIM3 chosen with --validation_simulator badread. There is no nf-core
    Badread module, so this one is local (biocontainers image).

    Amount: task.ext.args should carry --quantity (default 10x of the reference). If it does
    not, --quantity is set to n_reads x the mean of --length (Badread default 15000), so about
    n_reads reads are simulated.

    Badread writes per-base qualities from its qscore model, so the reads go through fastp
    like real reads and need no quality rewrite (unlike PBSIM3 errhmm). Each read header
    records where it came from (contig, strand, start-end), which ends up in
    missed_synthetic_reads.txt.

    Badread is single-threaded and slow: a 10x depth of a large reference (e.g. a whole human
    genome) is a lot of reads. Lower --quantity, or give an absolute amount (e.g. 50M), there.
*/
process BADREAD_SIMULATE {
    tag "$meta.id"
    label 'process_single'
    label 'process_long'

    conda "bioconda::badread=0.4.2"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/badread:0.4.2--pyhdfd78af_0'
        : 'biocontainers/badread:0.4.2--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(fasta)
    val n_reads

    output:
    tuple val(meta), path("${prefix}.fastq.gz"), emit: fastq
    tuple val("${task.process}"), val('badread'), eval('badread --version'), emit: versions_badread, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.synthetic"
    def args = task.ext.args ?: ''
    def m = (args =~ /--length\s+([0-9.]+)/)
    def length_mean = m.find() ? (m.group(1) as BigDecimal) : 15000
    def quantity = (args =~ /--quantity\s/).find() ? '' : "--quantity ${(n_reads * length_mean) as long}"
    """
    badread simulate \\
        --reference ${fasta} \\
        ${quantity} \\
        ${args} \\
        | gzip > ${prefix}.fastq.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.synthetic"
    """
    echo '' | gzip > ${prefix}.fastq.gz
    """
}
