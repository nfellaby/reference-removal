/*
    Simulate long reads from the reference with PBSIM3 (validation mode, ONT and PacBio).
    There is no nf-core PBSIM3 module, so this one is local. Same container as v2.

    PBSIM3 takes a depth, not a read count, so the depth is worked out from the reference
    length:  depth = n_reads x --length-mean / reference length. The read count is
    therefore approximate. A --depth in task.ext.args is used as given instead.

    The module sets --strategy wgs, --genome, --pass-num 1 and --prefix itself; leave them
    out of the args. PBSIM3 3.0.5 exits on options it does not know (e.g. --qscore-mean).

    Error/quality models: a bare model name in the args (e.g. --errhmm ERRHMM-ONT-HQ.model)
    is looked up in the data/ folder installed with PBSIM3; a path is used as given.

    Qualities: with --method errhmm PBSIM3 writes every base quality as '!' (Q0), and fastp
    (--qualified_quality_phred 10) would then drop every synthetic read. So errhmm reads get a
    fixed quality, task.ext.args2 (Phred, from --validation_errhmm_quality), on every base.
    The errors themselves still come from the error model. qshmm reads are left as simulated.

    PacBio: PBSIM3 simulates single-pass reads here (--pass-num 1). True HiFi needs multi-pass
    simulation plus ccs, which this does not do; a high --accuracy-mean approximates it.
*/
process PBSIM3_SIMULATE {
    tag "$meta.id"
    label 'process_low'

    conda "bioconda::pbsim3=3.0.5"
    container 'community.wave.seqera.io/library/pbsim3:3.0.5--86541aa3eccd4c3c'

    input:
    tuple val(meta), path(fasta)
    val n_reads

    output:
    tuple val(meta), path("${prefix}.fastq.gz"), emit: fastq
    tuple val(meta), path("${prefix}.maf.gz"),   emit: maf
    tuple val("${task.process}"), val('pbsim3'), val('3.0.5'), emit: versions_pbsim3, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.synthetic"
    // Bare model names -> the data/ folder shipped with PBSIM3
    def args = (task.ext.args ?: '').replaceAll(/--(errhmm|qshmm)\s+([^\s\/]+)/, '--$1 \\${PBSIM_DATA}/$2')
    def m = (args =~ /--length-mean\s+([0-9.]+)/)
    def length_mean = m.find() ? m.group(1) : '9000'   // PBSIM3 default
    // A --depth in the args replaces the depth worked out from the read count
    def dm = (args =~ /--depth\s+([0-9.]+)/)
    def fixed_depth = dm.find() ? dm.group(1) : null
    args = args.replaceAll(/--depth\s+[0-9.]+/, '')
    def errhmm_qual = (args =~ /--method\s+errhmm/).find() ? task.ext.args2 : null
    def is_gz = fasta.name.endsWith('.gz')
    def genome = is_gz ? fasta.baseName : fasta
    """
    PBSIM_DATA="\$(dirname "\$(command -v pbsim)")/../data"
    ${is_gz ? "gzip -cd ${fasta} > ${genome}" : ''}

    ref_len=\$(grep -v '^>' ${genome} | tr -d '\\n\\r ' | wc -c)
    depth=\$(awk -v n=${n_reads} -v l=${length_mean} -v g=\$ref_len 'BEGIN { printf "%.6f", n * l / g }')
    ${fixed_depth ? "depth=${fixed_depth}   # --depth given in the args" : ''}

    pbsim \\
        --strategy wgs \\
        --genome ${genome} \\
        --depth \$depth \\
        --pass-num 1 \\
        --prefix sim \\
        ${args}

    ${errhmm_qual != null
        ? "gzip -cd sim_*.fq.gz | awk -v qn=${errhmm_qual} 'BEGIN { Q = sprintf(\"%c\", qn + 33) } NR % 4 == 0 { n = length(\$0); while (length(Q) < n) Q = Q Q; \$0 = substr(Q, 1, n) } { print }' | gzip > ${prefix}.fastq.gz"
        : "cat sim_*.fq.gz > ${prefix}.fastq.gz"}
    cat sim_*.maf.gz > ${prefix}.maf.gz
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.synthetic"
    """
    echo '' | gzip > ${prefix}.fastq.gz
    echo '' | gzip > ${prefix}.maf.gz
    """
}
