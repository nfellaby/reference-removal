/*
    Remove every read that DIAMOND blastx placed on a reference protein.

    Input hits are tabular (-outfmt 6) with qseqid in column 1. Read IDs are normalised by
    dropping a trailing /1 or /2, and seqkit matches on the same normalised ID, so a hit on
    EITHER mate removes the whole pair (same rule as Deacon and minimap2).

    The nf-core SEQKIT_GREP module takes one FASTQ and one shared pattern file, so it cannot
    filter both mates of a pair against a per-sample hit list; this local module does that.
*/
process DIAMOND_REMOVE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::seqkit=2.13.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/29/297e985dd395d87f9089b314dbe685ddce59fa0770c4d1f5e1009bc7b6ec7a8d/data'
        : 'community.wave.seqera.io/library/seqkit:2.13.0--3bacfb68370dd835'}"

    input:
    tuple val(meta), path(reads, stageAs: 'in/*'), path(hits)

    output:
    tuple val(meta), path("${prefix}.clean*.fastq.gz"),   emit: reads
    tuple val(meta), path("${prefix}.removed*.fastq.gz"), emit: removed, optional: true
    tuple val(meta), path("${prefix}.hit_ids.txt"),       emit: ids
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/^.*v//'"), emit: versions_seqkit, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.diamond"
    def files       = [ reads ].flatten().sort { f -> f.name }
    def suffixes    = meta.single_end ? [ '' ] : [ '_1', '_2' ]
    def id_regexp   = '^(\\S+?)(?:/[12])?(?:\\s|$)'
    def save_removed = params.save_removed_reads
    def pairs = [ files, suffixes ].transpose()
    // A sample with no hits gives an empty pattern file: seqkit warns and keeps every read
    def filter = pairs.collect { f, s ->
        def kept = "seqkit grep --threads ${task.cpus} -v --id-regexp '${id_regexp}' -f ${prefix}.hit_ids.txt ${f} -o ${prefix}.clean${s}.fastq.gz"
        def gone = "seqkit grep --threads ${task.cpus} --id-regexp '${id_regexp}' -f ${prefix}.hit_ids.txt ${f} -o ${prefix}.removed${s}.fastq.gz"
        save_removed ? "${kept}\n    ${gone}" : kept
    }.join('\n    ')
    """
    cut -f1 ${hits} | sed -E 's#/[12]\$##' | sort -u > ${prefix}.hit_ids.txt

    ${filter}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.diamond"
    def suffixes = meta.single_end ? [ '' ] : [ '_1', '_2' ]
    def touches  = suffixes.collect { s -> "echo '' | gzip > ${prefix}.clean${s}.fastq.gz" }.join('\n    ')
    """
    touch ${prefix}.hit_ids.txt
    ${touches}
    """
}
