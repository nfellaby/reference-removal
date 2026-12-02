/*
    Count synthetic (SYNREF_ prefix) and background reads in one stage's FASTQ files, and
    list the synthetic read headers (they carry the simulated position on the reference),
    and write every read id at this stage (for the accuracy-stratified metrics).
*/
process VALIDATION_COUNT {
    tag "${meta.id}:${meta.stage}"
    label 'process_single'

    conda "bioconda::seqkit=2.13.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/29/297e985dd395d87f9089b314dbe685ddce59fa0770c4d1f5e1009bc7b6ec7a8d/data'
        : 'community.wave.seqera.io/library/seqkit:2.13.0--3bacfb68370dd835'}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.stage}.origin_counts.tsv"), path("${meta.id}.${meta.stage}.synthetic_names.txt"), emit: counts
    tuple val(meta), path("${meta.id}.${meta.stage}.read_ids.txt.gz"),                                                       emit: ids

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = "${meta.id}.${meta.stage}"
    """
    for f in ${[ reads ].flatten().join(' ')}; do
        seqkit seq --name \$f
    done > names.txt

    grep '^SYNREF_' names.txt > ${prefix}.synthetic_names.txt || true
    synthetic=\$(wc -l < ${prefix}.synthetic_names.txt)
    total=\$(wc -l < names.txt)

    printf 'stage\\tsynthetic\\tbackground\\n${meta.stage}\\t%s\\t%s\\n' "\$synthetic" "\$(( total - synthetic ))" > ${prefix}.origin_counts.tsv
    cut -d ' ' -f 1 names.txt | gzip -1 > ${prefix}.read_ids.txt.gz
    rm names.txt
    """

    stub:
    def prefix = "${meta.id}.${meta.stage}"
    """
    printf 'stage\\tsynthetic\\tbackground\\n${meta.stage}\\t0\\t0\\n' > ${prefix}.origin_counts.tsv
    touch ${prefix}.synthetic_names.txt
    echo '' | gzip > ${prefix}.read_ids.txt.gz
    """
}
