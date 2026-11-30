/*
    Turn one sample's per-stage synthetic/background counts into validation metrics:
    one row per removal step plus an overall row (see bin/validation_metrics.py), and the
    list of synthetic reads that survived every step (false negatives).
*/
process VALIDATION_SUMMARY {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    tuple val(meta), val(stages), path(counts, stageAs: 'counts/stage_*.tsv'), path(final_synthetic_names)
    val tools

    output:
    tuple val(meta), path("${meta.id}.validation_metrics.tsv"), emit: tsv
    tuple val(meta), path("${meta.id}.missed_synthetic_reads.txt"), emit: missed

    when:
    task.ext.when == null || task.ext.when

    script:
    // stages and counts are in pipeline order: raw, qc, deacon, minimap2, diamond, kraken2
    def stage_args = [ stages, [ counts ].flatten() ].transpose().collect { s, f -> "${s}=${f}" }.join(' ')
    """
    validation_metrics.py \\
        --sample ${meta.background} \\
        --platform ${meta.platform} \\
        --layout ${meta.single_end ? 'single' : 'paired'} \\
        --tools ${tools} \\
        --stage-counts ${stage_args} \\
        --final-synthetic-names ${final_synthetic_names} \\
        -o ${meta.id}.validation_metrics.tsv \\
        --missed ${meta.id}.missed_synthetic_reads.txt
    """

    stub:
    """
    printf 'sample\\n${meta.background}\\n' > ${meta.id}.validation_metrics.tsv
    touch ${meta.id}.missed_synthetic_reads.txt
    """
}
