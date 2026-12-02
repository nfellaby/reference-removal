/*
    MultiQC sections from the combined validation tables (bin/validation_accuracy_mqc.py):
    sensitivity and false-positive rate against read accuracy (validation_by_accuracy.tsv),
    a table of the false negatives / false positives against the true positives / true
    negatives (validation_fp_fn_comparison.tsv), and read length, observed Q and true Q
    distributions of each group (validation_distributions.tsv).
*/
process VALIDATION_ACCURACY_MQC {
    tag "validation"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    path(tsv)
    path(comparison)
    path(distributions)

    output:
    path("*_mqc.json"), optional: true, emit: mqc

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    validation_accuracy_mqc.py ${tsv} \\
        --comparison ${comparison} \\
        --distributions ${distributions} \\
        ${args}
    """

    stub:
    """
    echo '{}' > validation_sensitivity_observed_mqc.json
    """
}
