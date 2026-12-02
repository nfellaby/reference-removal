/*
    Spike synthetic reference reads into a background sample (validation mode).

    Every synthetic read name gets the prefix SYNREF_, which is how the validation report
    tells synthetic (should be removed) from background (should be kept) reads at every
    step (any original read names work; a file that is already tagged is not tagged twice).
    Synthetic reads are appended after the background reads, mate files in step, so
    pairs stay in order.
*/
process VALIDATION_SPIKE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::seqkit=2.13.0"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/29/297e985dd395d87f9089b314dbe685ddce59fa0770c4d1f5e1009bc7b6ec7a8d/data'
        : 'community.wave.seqera.io/library/seqkit:2.13.0--3bacfb68370dd835'}"

    input:
    tuple val(meta), path(background, stageAs: 'background/*'), path(synthetic, stageAs: 'synthetic/*')

    output:
    tuple val(meta), path("${meta.id}{,_R1,_R2}.spiked.fastq.gz"), emit: reads

    when:
    task.ext.when == null || task.ext.when

    script:
    def bg    = [ background ].flatten().sort { f -> f.name }
    def syn   = [ synthetic ].flatten().sort { f -> f.name }
    def names = meta.single_end ? [ "${meta.id}.spiked.fastq.gz" ] : [ "${meta.id}_R1.spiked.fastq.gz", "${meta.id}_R2.spiked.fastq.gz" ]
    // Single-end Illumina: wgsim always writes pairs, so only read 1 is used
    def syn_used = meta.single_end ? [ syn[0] ] : syn
    // Any read names work: SYNREF_ is added to every synthetic read (once, if a reused file is
    // already tagged). Each input is checked first so a failure says which file and why.
    def cmds = [ bg, syn_used, names ].transpose().collect { b, s, out ->
        """for f in ${b} ${s}; do
        [ -r "\$f" ] || { echo "ERROR: cannot read \$f -> \$(readlink -f "\$f") (missing, or not visible inside the container)" >&2; exit 1; }
        seqkit stats --quiet "\$f" > /dev/null || { echo "ERROR: \$f is not a readable FASTQ (truncated or corrupt gzip?)" >&2; exit 1; }
    done
    seqkit replace --threads ${task.cpus} -p '^(SYNREF_)?' -r 'SYNREF_' ${s} -o synthetic_renamed.fastq.gz \\
        || { echo "ERROR: seqkit could not rename the reads in ${s}" >&2; exit 1; }
    cat ${b} synthetic_renamed.fastq.gz > ${out} || { echo "ERROR: could not write ${out} (disk full?)" >&2; exit 1; }
    rm synthetic_renamed.fastq.gz"""
    }.join('\n    ')
    """
    ${cmds}
    """

    stub:
    def names = meta.single_end ? [ "${meta.id}.spiked.fastq.gz" ] : [ "${meta.id}_R1.spiked.fastq.gz", "${meta.id}_R2.spiked.fastq.gz" ]
    """
    ${names.collect { n -> "echo '' | gzip > ${n}" }.join('\n    ')}
    """
}
