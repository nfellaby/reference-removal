/*
    Per-sample read accounting: how many reads survive each stage, and (if Kraken2 ran)
    how many final reads are still assigned to the reference taxa.
    One TSV row per sample; rows are concatenated into removal_summary.tsv in the workflow.
*/
process READ_ACCOUNTING {
    tag "$meta.id"
    label 'process_single'

    conda "conda-forge::python=3.12"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'quay.io/biocontainers/python:3.12'}"

    input:
    tuple val(meta), path(raw_stats), path(clean_stats), path(deacon_json), path(kraken2_report)
    val reference_taxids

    output:
    tuple val(meta), path("${meta.id}.removal_summary.tsv"), emit: tsv

    when:
    task.ext.when == null || task.ext.when

    script:
    def kraken = kraken2_report ? "--kraken2-report ${kraken2_report}" : ''
    def taxids = reference_taxids ? "--reference-taxids '${reference_taxids}'" : ''
    """
    summarise_removal.py \\
        --sample ${meta.id} \\
        --platform ${meta.platform} \\
        --layout ${meta.single_end ? 'single' : 'paired'} \\
        --raw-stats ${raw_stats} \\
        --clean-stats ${clean_stats} \\
        --deacon-json ${deacon_json} \\
        ${kraken} ${taxids} \\
        --residual-threshold ${params.residual_reference_threshold} \\
        -o ${meta.id}.removal_summary.tsv
    """

    stub:
    """
    printf 'sample\\n${meta.id}\\n' > ${meta.id}.removal_summary.tsv
    """
}
