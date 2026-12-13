#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-cmgg/preprocessing
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-cmgg/preprocessing
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_preprocessing_pipeline'
include { PREPROCESSING           } from './workflows/preprocessing'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_preprocessing_pipeline'
include { samplePublishDir        } from './subworkflows/local/utils_nfcmgg_preprocessing_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

params {

    // Path to comma-separated or yaml file containing information about the samples in the experiment.
    input: Path

    // The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.
    outdir: String

    // Email address for completion summary.
    email: String?

    // MultiQC report title. Printed as page header, used for filename if not otherwise specified.
    multiqc_title: String?

    genomes: Map = [:]

    // Specify how many reads each split of a FastQ file contains. Set 0 to turn off splitting at all.
    split_fastq: Integer = 0

    // Directory containing gene list bed files for granular coverage analysis
    genelists: Path?

    // Git commit id for Institutional configs.
    custom_config_version: String = 'master'

    // Base directory for Institutional configs.
    custom_config_base: String

    // Institutional config name.
    config_profile_name: String?

    // Institutional config description.
    config_profile_description: String?

    // Institutional config contact information.
    config_profile_contact: String?

    // Institutional config URL link.
    config_profile_url: String?

    // Display version and exit.
    version: Boolean = false

    // Method used to save pipeline results to output directory.
    publish_dir_mode: String = 'copy'

    // Email address for completion summary, only when pipeline fails.
    email_on_fail: String?

    // Send plain-text email instead of HTML.
    plaintext_email: Boolean = false

    // File size limit when attaching MultiQC reports to summary emails.
    max_multiqc_email_size: String = '25.MB'

    // Do not use coloured log outputs.
    monochrome_logs: Boolean = false

    // Custom config file to supply to MultiQC.
    multiqc_config: Path?

    // Custom logo file to supply to MultiQC. File name must also be set in the MultiQC config file
    multiqc_logo: Path?

    // Custom MultiQC yaml file containing HTML including a methods description.
    multiqc_methods_description: Path?

    // Boolean whether to validate parameters against the schema at runtime
    validate_params: Boolean = true

    // Base URL or local path to location of pipeline test dataset files
    pipelines_testdata_base_path: String = 'https://raw.githubusercontent.com/nf-core/test-datasets/'

    // Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss.
    trace_report_suffix: String

    // Display the help message.
    help = false

    // Display the full detailed help message.
    help_full: Boolean = false

    // Display hidden parameters in the help message (only works when --help or --help_full are provided).
    show_hidden: Boolean = false

    // Directory / URL base for iGenomes references.
    igenomes_base: String = '/references'
}

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    //
    // WORKFLOW: Run main workflow
    //
    PREPROCESSING(
        PIPELINE_INITIALISATION.out.samplesheet,
        params.genomes,
        params.genelists,
        params.multiqc_config
            ? [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true), params.multiqc_config]
            : [file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true)],
        params.multiqc_logo ? params.multiqc_logo : [],
        params.multiqc_methods_description ?: file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true),
        params.outdir,
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        PREPROCESSING.out.multiqc_report,
    )

    publish:
    demultiplex_reports             = PREPROCESSING.out.demultiplex_reports.transpose()
    demultiplex_logs                = PREPROCESSING.out.demultiplex_logs.transpose()
    demultiplex_interop             = PREPROCESSING.out.demultiplex_interop.transpose(by: 1)
    fastq                           = PREPROCESSING.out.fastq.transpose()
    falco_html                      = PREPROCESSING.out.falco_html.transpose()
    falco_txt                       = PREPROCESSING.out.falco_txt.transpose()
    fastp_json                      = PREPROCESSING.out.fastp_json
    fastp_html                      = PREPROCESSING.out.fastp_html
    crams                           = PREPROCESSING.out.crams
    rna_splice_junctions            = PREPROCESSING.out.rna_splice_junctions
    rna_junctions                   = PREPROCESSING.out.rna_junctions
    align_reports                   = PREPROCESSING.out.align_reports
    sormadup_metrics                = PREPROCESSING.out.sormadup_metrics
    fgumi_group_family_sizes        = PREPROCESSING.out.fgumi_group_family_sizes
    fgumi_grouping_metrics          = PREPROCESSING.out.fgumi_grouping_metrics
    fgumi_position_group_sizes      = PREPROCESSING.out.fgumi_position_group_sizes
    fgumi_simplex_family_sizes      = PREPROCESSING.out.fgumi_simplex_family_sizes
    fgumi_simplex_umi_counts        = PREPROCESSING.out.fgumi_simplex_umi_counts
    fgumi_simplex_yield_metrics     = PREPROCESSING.out.fgumi_simplex_yield_metrics
    fgumi_consensus_metrics         = PREPROCESSING.out.fgumi_consensus_metrics
    fgumi_filtering_metrics         = PREPROCESSING.out.fgumi_filtering_metrics
    mosdepth_global                 = PREPROCESSING.out.mosdepth_global
    mosdepth_summary                = PREPROCESSING.out.mosdepth_summary
    mosdepth_regions                = PREPROCESSING.out.mosdepth_regions
    mosdepth_per_base_d4            = PREPROCESSING.out.mosdepth_per_base_d4
    mosdepth_per_base_bed           = PREPROCESSING.out.mosdepth_per_base_bed
    mosdepth_per_base_csi           = PREPROCESSING.out.mosdepth_per_base_csi
    mosdepth_regions_bed            = PREPROCESSING.out.mosdepth_regions_bed
    mosdepth_regions_csi            = PREPROCESSING.out.mosdepth_regions_csi
    mosdepth_quantized_bed          = PREPROCESSING.out.mosdepth_quantized_bed
    mosdepth_quantized_csi          = PREPROCESSING.out.mosdepth_quantized_csi
    mosdepth_thresholds_bed         = PREPROCESSING.out.mosdepth_thresholds_bed
    mosdepth_thresholds_csi         = PREPROCESSING.out.mosdepth_thresholds_csi
    samtools_coverage               = PREPROCESSING.out.samtools_coverage
    panelcoverage                   = PREPROCESSING.out.panelcoverage
    samtools_stats                  = PREPROCESSING.out.samtools_stats
    samtools_flagstat               = PREPROCESSING.out.samtools_flagstat
    samtools_idxstats               = PREPROCESSING.out.samtools_idxstats
    riker_alignment_metrics         = PREPROCESSING.out.riker_alignment_metrics
    riker_base_dist                 = PREPROCESSING.out.riker_base_dist
    riker_mean_qual                 = PREPROCESSING.out.riker_mean_qual
    riker_qual_dist                 = PREPROCESSING.out.riker_qual_dist
    riker_error_mismatch            = PREPROCESSING.out.riker_error_mismatch
    riker_error_overlap             = PREPROCESSING.out.riker_error_overlap
    riker_error_indel               = PREPROCESSING.out.riker_error_indel
    riker_gcbias_detail             = PREPROCESSING.out.riker_gcbias_detail
    riker_gcbias_summary            = PREPROCESSING.out.riker_gcbias_summary
    riker_hybcap_metrics            = PREPROCESSING.out.riker_hybcap_metrics
    riker_hybcap_per_target         = PREPROCESSING.out.riker_hybcap_per_target
    riker_hybcap_per_base           = PREPROCESSING.out.riker_hybcap_per_base
    riker_isize_metrics             = PREPROCESSING.out.riker_isize_metrics
    riker_isize_histogram           = PREPROCESSING.out.riker_isize_histogram
    riker_wgs_metrics               = PREPROCESSING.out.riker_wgs_metrics
    riker_wgs_coverage              = PREPROCESSING.out.riker_wgs_coverage
    riker_wgs_per_base_bw           = PREPROCESSING.out.riker_wgs_per_base_bw
    riker_pdf                       = PREPROCESSING.out.riker_pdf
    riker_rna_biotype               = PREPROCESSING.out.riker_rna_biotype
    riker_rna_insert_size_histogram = PREPROCESSING.out.riker_rna_insert_size_histogram
    riker_rna_insert_size           = PREPROCESSING.out.riker_rna_insert_size
    riker_rna_metrics               = PREPROCESSING.out.riker_rna_metrics
    md5sums                         = PREPROCESSING.out.md5sums
    multiqc_report                  = PREPROCESSING.out.multiqc_report
    multiqc_data                    = PREPROCESSING.out.multiqc_data
    multiqc_plots                   = PREPROCESSING.out.multiqc_plots
    multiqcsav_report               = PREPROCESSING.out.multiqcsav_report
    multiqcsav_data                 = PREPROCESSING.out.multiqcsav_data
    multiqcsav_plots                = PREPROCESSING.out.multiqcsav_plots
}

output {
    demultiplex_reports {
        path { meta, report ->
            report >> (meta.lane ? "Reports/L00${meta.lane}/${report.name}" : "Reports/${report.name}")
        }
    }
    demultiplex_logs {
        path { meta, log ->
            log >> (meta.lane ? "Logs/L00${meta.lane}/${log.name}" : "Logs/${log.name}")
        }
    }
    demultiplex_interop {
        path { _meta, bin ->
            bin >> "InterOp/${bin.name}"
        }
    }
    fastq {
        path { meta, fastq ->
            fastq >> "${samplePublishDir(meta)}/${fastq.name}"
        }
    }
    falco_html {
        path { meta, html ->
            html >> "${samplePublishDir(meta)}/${html.name}"
        }
    }
    falco_txt {
        path { meta, txt ->
            txt >> "${samplePublishDir(meta)}/${txt.name}"
        }
    }
    fastp_json {
        path { meta, json ->
            json >> "${samplePublishDir(meta)}/${json.name}"
        }
    }
    fastp_html {
        path { meta, html ->
            html >> "${samplePublishDir(meta)}/${html.name}"
        }
    }
    crams {
        path { meta, cram, crai ->
            cram >> "${samplePublishDir(meta)}/${meta.samplename}.cram"
            crai >> "${samplePublishDir(meta)}/${meta.samplename}.cram.crai"
        }
    }
    rna_splice_junctions {
        path { meta, sjt ->
            sjt >> "${samplePublishDir(meta)}/${sjt.name}"
        }
    }
    rna_junctions {
        path { meta, junctions ->
            junctions >> "${samplePublishDir(meta)}/${junctions.name}"
        }
    }
    align_reports {
        path { meta, log ->
            log >> "${samplePublishDir(meta)}/${log.name}"
        }
    }
    sormadup_metrics {
        path { meta, metrics ->
            metrics >> "${samplePublishDir(meta)}/${meta.samplename}.duplicate_metrics.txt"
        }
    }
    fgumi_group_family_sizes {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_grouping_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_position_group_sizes {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_simplex_family_sizes {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_simplex_umi_counts {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_simplex_yield_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_consensus_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    fgumi_filtering_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_global {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_summary {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_regions {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_per_base_d4 {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_per_base_bed {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_per_base_csi {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_regions_bed {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_regions_csi {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_quantized_bed {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_quantized_csi {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_thresholds_bed {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    mosdepth_thresholds_csi {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    samtools_coverage {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    panelcoverage {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    samtools_stats {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    samtools_flagstat {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    samtools_idxstats {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_alignment_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_base_dist {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_mean_qual {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_qual_dist {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_error_mismatch {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_error_overlap {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_error_indel {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_gcbias_detail {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_gcbias_summary {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_hybcap_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_hybcap_per_target {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_hybcap_per_base {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_isize_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_isize_histogram {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_wgs_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_wgs_coverage {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_wgs_per_base_bw {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_pdf {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_rna_biotype {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_rna_insert_size_histogram {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_rna_insert_size {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    riker_rna_metrics {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    md5sums {
        path { meta, _file ->
            return "${samplePublishDir(meta)}/"
        }
    }
    multiqcsav_report {
        path "multiqc/"
    }
    multiqcsav_data {
        path "multiqc/"
    }
    multiqcsav_plots {
        path "multiqc/"
    }
    multiqc_report {
        path { meta, _file ->
            return (meta.id ? "${meta.id}/multiqc/" : "multiqc/")
        }
    }
    multiqc_data {
        path { meta, _file ->
            return (meta.id ? "${meta.id}/multiqc/" : "multiqc/")
        }
    }
    multiqc_plots {
        path { meta, _file ->
            return (meta.id ? "${meta.id}/multiqc/" : "multiqc/")
        }
    }
}
