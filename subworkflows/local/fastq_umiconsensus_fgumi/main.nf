#!/usr/bin/env nextflow

// MODULES
include { FGUMI_MERGE                            } from "../../../modules/nf-core/fgumi/merge/main.nf"
include { FGUMI_RUNALL as CONSENSUS_FGUMI_RUNALL } from "../../../modules/nf-core/fgumi/runall/main.nf"
include { FGUMI_RUNALL as RAW_FGUMI_RUNALL       } from "../../../modules/nf-core/fgumi/runall/main.nf"

// FUNCTIONS
include { getGenomeAttribute                     } from '../../local/utils_nfcore_preprocessing_pipeline'

workflow FASTQ_UMICONSENSUS_FGUMI {
    take:
    ch_meta_fastqs // channel: [mandatory] [meta, fastqs]

    main:
    // Phase 1: extract UMIs, align with bwa-mem3, zipper tags, and template-coordinate sort per lane/chunk.
    RAW_FGUMI_RUNALL(
        ch_meta_fastqs.map { meta, fastqs ->
            [
                meta,
                fastqs,
                (meta.readgroup?.LB ?: meta.library ?: meta.id),
                getGenomeAttribute(meta.genome_data, 'fasta'),
                getGenomeAttribute(meta.genome_data, 'fai'),
                getGenomeAttribute(meta.genome_data, 'dict'),
                getGenomeAttribute(meta.genome_data, 'bwamem3'),
            ]
        },
        'extract',
        'sort',
    )

    def ch_merge_input = RAW_FGUMI_RUNALL.out.bam
        .map { meta, files ->
            def gk = (meta.chunks as Integer ?: 1)
            return [
                groupKey(
                    meta - meta.subMap('readgroup', 'chunks') + [id: meta.id ==~ /^\d{4}\..*$/ ? meta.id[5..-1] : meta.id],
                    gk,
                ),
                files,
            ]
        }
        .groupTuple()
        .map { meta, files ->
            def gk = (meta.count as Integer ?: 1)
            return [
                groupKey(
                    meta - meta.subMap('count') + [id: meta.samplename ?: meta.id],
                    gk,
                ),
                files,
            ]
        }
        .groupTuple()
        .map { meta, files ->
            return [meta, files.flatten()]
        }

    // Skip FGUMI_MERGE when a sample produces a single Phase 1 BAM (single lane / unsplit FASTQ).
    ch_merge_input
        .branch { meta, bams ->
            multi: bams.size() > 1
            return [meta, bams]
            single: true
            return [meta, bams[0]]
        }
        .set { ch_grouped_bams }

    FGUMI_MERGE(
        ch_grouped_bams.multi
    )

    // Phase 2: group UMIs, call simplex consensus, filter, realign with bwa-mem3, and coordinate sort per sample.
    CONSENSUS_FGUMI_RUNALL(
        ch_grouped_bams.single.mix(FGUMI_MERGE.out.bam).map { meta, bam ->
            [
                meta,
                bam,
                '',
                getGenomeAttribute(meta.genome_data, 'fasta'),
                getGenomeAttribute(meta.genome_data, 'fai'),
                getGenomeAttribute(meta.genome_data, 'dict'),
                getGenomeAttribute(meta.genome_data, 'bwamem3'),
            ]
        },
        'group',
        'filter',
    )

    emit:
    bam                   = CONSENSUS_FGUMI_RUNALL.out.bam.map { meta, bam -> [meta, bam, []] }
    group_family_sizes    = CONSENSUS_FGUMI_RUNALL.out.group_family_sizes
    grouping_metrics      = CONSENSUS_FGUMI_RUNALL.out.grouping_metrics
    position_group_sizes  = CONSENSUS_FGUMI_RUNALL.out.position_group_sizes
    simplex_family_sizes  = CONSENSUS_FGUMI_RUNALL.out.simplex_family_sizes
    simplex_umi_counts    = CONSENSUS_FGUMI_RUNALL.out.simplex_umi_counts
    simplex_yield_metrics = CONSENSUS_FGUMI_RUNALL.out.simplex_yield_metrics
    consensus_metrics     = CONSENSUS_FGUMI_RUNALL.out.consensus_metrics
    filtering_metrics     = CONSENSUS_FGUMI_RUNALL.out.filtering_metrics
}
