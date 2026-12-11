// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process FGUMI_RUNALL {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f5/f5c9ad9982b305e1991119fa62a4cb3e51f85cc25d37535da335867d4df01670/data'
        : 'community.wave.seqera.io/library/bwa-mem3_fgumi_coreutils_findutils:586e53443c420260'}"

    input:
    tuple val(meta), path(reads), val(library), path(fasta), path(fai), path(dict), path(index)
    val start_from
    val stop_after

    output:
    tuple val(meta), path("${prefix}.bam"), emit: bam
    tuple val(meta), path("${prefix}.group.family_sizes.txt"), emit: group_family_sizes, optional: true
    tuple val(meta), path("${prefix}.group.grouping_metrics.txt"), emit: grouping_metrics, optional: true
    tuple val(meta), path("${prefix}.group.position_group_sizes.txt"), emit: position_group_sizes, optional: true
    tuple val(meta), path("${prefix}.simplex.family_sizes.txt"), emit: simplex_family_sizes, optional: true
    tuple val(meta), path("${prefix}.simplex.umi_counts.txt"), emit: simplex_umi_counts, optional: true
    tuple val(meta), path("${prefix}.simplex.simplex_yield_metrics.txt"), emit: simplex_yield_metrics, optional: true
    tuple val(meta), path("${prefix}.simplex.stats.txt"), emit: consensus_metrics, optional: true
    tuple val(meta), path("${prefix}.filter.stats.txt"), emit: filtering_metrics, optional: true
    tuple val("${task.process}"), val('fgumi'), eval('fgumi --version | sed "s/^fgumi //"'), topic: versions, emit: versions_fgumi
    tuple val("${task.process}"), val('bwamem3'), eval("bwa-mem3 version | sed -nE '1 s/^([0-9]+(\\.[0-9]+)+).*/\\1/p'"), topic: versions, emit: versions_bwamem3

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sample = meta.readgroup?.SM ?: meta.samplename ?: meta.id
    def input = start_from == 'extract'
        ? "--extract::inputs ${reads} --extract::sample ${sample} --extract::library ${library}"
        : "--input ${reads}"
    if ("${reads}" == "${prefix}.bam") {
        error("Input and output names are the same, use \"task.ext.prefix\" to disambiguate!")
    }
    // The aligner reads its index from the `--ref` path, so the FASTA and the index must share one prefix
    def link_reference = index
        ? """
        # The index is a directory or a list of files: search the work directory, as bwamem3/mem does
        INDEX=`find -L ./ -name "*.amb" ! -name "*.meth.amb" | sed 's/\\.amb\$//'`
        REF=reference/`basename \$INDEX`
        mkdir reference
        for file in \$INDEX.*; do ln -s `realpath \$file` reference/; done
        ln -sf `realpath ${fasta}` \$REF
        ln -sf `realpath ${fai}` \$REF.fai
        ln -sf `realpath ${dict}` \$REF.dict
        """.stripIndent()
        : "REF=${fasta}"
    def reference = fasta ? "--ref \$REF" : ''
    """
    ${link_reference}

    fgumi runall \\
        --start-from ${start_from} \\
        --stop-after ${stop_after} \\
        ${input} \\
        ${reference} \\
        --output ${prefix}.bam \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def touch_metrics = start_from == 'group'
        ? """
        touch ${prefix}.group.family_sizes.txt
        touch ${prefix}.group.grouping_metrics.txt
        touch ${prefix}.group.position_group_sizes.txt
        touch ${prefix}.simplex.family_sizes.txt
        touch ${prefix}.simplex.umi_counts.txt
        touch ${prefix}.simplex.simplex_yield_metrics.txt
        touch ${prefix}.simplex.stats.txt
        touch ${prefix}.filter.stats.txt
        """.stripIndent()
        : ''
    """
    touch ${prefix}.bam
    ${touch_metrics}
    """
}
