/*
    Deacon in *search* mode: keep only reads that match the reference index.
    This is the inverse of nf-core DEACON_FILTER (which always passes -d / deplete)
    and gives a per-sample record of exactly what stage 1 removed.

    Kept local because the nf-core module hard-codes -d. Candidate for an upstream
    nf-core PR (e.g. a `deplete` val input) so this module can be dropped.
*/
process DEACON_SEARCH {
    tag "$meta.id"
    label 'process_medium'

    // Same container as nf-core deacon/filter so the index format always matches
    conda "bioconda::deacon=0.15.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f6/f628781900b19a962ce706a66d7b1d83c26acb5b08d5085947ae1bbea879b1f8/data'
        : 'community.wave.seqera.io/library/deacon:0.15.0--ac1f965b3a6ea82e'}"

    input:
    tuple val(meta), path(index), path(reads)

    output:
    tuple val(meta), path("${prefix}*.fq.gz"), emit: fastq
    tuple val(meta), path("${prefix}.json")  , emit: log
    tuple val("${task.process}"), val('deacon'), eval('deacon --version | head -n1 | sed "s/deacon //g"'), emit: versions_deacon, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.deacon_removed"
    def out = (reads instanceof List) ? "-o ${prefix}_1.fq -O ${prefix}_2.fq" : "> ${prefix}.fq"
    """
    deacon \\
        filter \\
        --threads ${task.cpus} \\
        $args \\
        --summary ${prefix}.json \\
        $index \\
        $reads \\
        $out

    gzip -f ${prefix}*.fq
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.deacon_removed"
    """
    echo | gzip > ${prefix}.fq.gz
    touch ${prefix}.json
    """
}
