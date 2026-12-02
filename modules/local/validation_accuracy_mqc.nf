/*
    MultiQC line graphs of sensitivity and false-positive rate against read accuracy, from
    the combined validation_by_accuracy.tsv (bin/validation_accuracy_mqc.py).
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

    output:
    path("*_mqc.json"), optional: true, emit: mqc

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    validation_accuracy_mqc.py ${tsv} ${args}
    """

    stub:
    """
    echo '{}' > validation_sensitivity_observed_mqc.json
    """
}
