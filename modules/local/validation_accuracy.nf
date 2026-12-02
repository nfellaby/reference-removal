/*
    Validation metrics stratified by read accuracy (bin/validation_accuracy.py): for each
    removal step, in the order it ran, TP/FN/FP/TN per accuracy bin, by observed accuracy
    (mean base quality, every read) and by true identity (from the simulator, synthetic
    reads only), plus quality and length quartiles for each group, their histograms, and
    the false negatives / false positives compared with the true positives / true negatives.
*/
process VALIDATION_ACCURACY {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(entry_reads, stageAs: 'entry/*'), val(stages), path(ids, stageAs: 'ids/stage_*.txt.gz'), path(maf, stageAs: 'maf/*')
    val tools
    val bins

    output:
    tuple val(meta), path("${meta.id}.validation_by_accuracy.tsv"), emit: tsv
    tuple val(meta), path("${meta.id}.validation_group_quality.tsv"), emit: group_quality
    tuple val(meta), path("${meta.id}.validation_distributions.tsv"), emit: distributions
    tuple val(meta), path("${meta.id}.validation_fp_fn_comparison.tsv"), emit: comparison

    when:
    task.ext.when == null || task.ext.when

    script:
    // stages and ids are in run order: entry stage (qc or raw), then each removal step
    def stage_args = [ stages, [ ids ].flatten() ].transpose().collect { s, f -> "${s}=${f}" }.join(' ')
    def maf_args   = [ maf ].flatten() ? "--maf ${[ maf ].flatten().join(' ')}" : ''
    """
    validation_accuracy.py \\
        --sample ${meta.background} \\
        --platform ${meta.platform} \\
        --layout ${meta.single_end ? 'single' : 'paired'} \\
        --tools ${tools} \\
        --entry-reads ${[ entry_reads ].flatten().join(' ')} \\
        --stage-names ${stage_args} \\
        ${maf_args} \\
        --bins '${bins}' \\
        -o ${meta.id}.validation_by_accuracy.tsv \\
        --group-quality ${meta.id}.validation_group_quality.tsv \\
        --distributions ${meta.id}.validation_distributions.tsv \\
        --comparison ${meta.id}.validation_fp_fn_comparison.tsv
    """

    stub:
    """
    printf 'sample\\n${meta.background}\\n' > ${meta.id}.validation_by_accuracy.tsv
    printf 'sample\\n${meta.background}\\n' > ${meta.id}.validation_group_quality.tsv
    printf 'sample\\n${meta.background}\\n' > ${meta.id}.validation_distributions.tsv
    printf 'sample\\n${meta.background}\\n' > ${meta.id}.validation_fp_fn_comparison.tsv
    """
}
