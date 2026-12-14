#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
nf-core/createpanelrefs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
Github : https://github.com/nf-core/createpanelrefs
Website: https://nf-co.re/createpanelrefs
Slack  : https://nfcore.slack.com/channels/createpanelrefs
----------------------------------------------------------------------------------------
 */

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { CREATEPANELREFS         } from './workflows/createpanelrefs'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_createpanelrefs_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_createpanelrefs_pipeline'
include { PREPARE_GENOME          } from './subworkflows/local/prepare_genome'
include { MULTIQC                 } from './modules/nf-core/multiqc'
include { defineToolsList         } from './subworkflows/local/utils_nfcore_createpanelrefs_pipeline'
include { paramsSummaryMap        } from 'plugin/nf-schema'
include { citationsOnTheFly       } from 'plugin/nf-core-utils'
include { getGenomeAttribute      } from 'plugin/nf-core-utils'
include { methodsDescriptionText  } from 'plugin/nf-core-utils'
include { paramsSummaryMultiqc    } from 'plugin/nf-core-utils'
include { softwareVersionsToYAML  } from 'plugin/nf-core-utils'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

params {

    // ---- Input/output options ----

    // Path to comma-separated file containing information about the samples in the experiment.
    input: String?

    // The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.
    outdir: String?

    // Email address for completion summary.
    email: String?

    // MultiQC report title. Printed as page header, used for filename if not otherwise specified.
    multiqc_title: String?

    // ---- Main options ----

    // Tools to use for building Panel of Normals or models.
    tools: String?

    // ---- Reference genome options ----

    // Name of iGenomes reference.
    genome: String?

    // Do not load the iGenomes reference config.
    igenomes_ignore: Boolean = false

    // The base path to the igenomes reference files
    igenomes_base: String = 's3://ngi-igenomes/igenomes/'

    // Path to FASTA genome file.
    fasta: String?

    // Path to fasta index file
    fai: String?

    // Path to sequence dictionary file
    dict: String?

    // Path to directory for a bed file containing regions to be exluded from the analysis.
    gcnv_exclude_bed: String?

    // Path to directory for exclude_interval_list file.
    gcnv_exclude_interval_list: String?

    // Path to Umap single-read mappability track in .bed or .bed.gz format. Overlapping intervals must be merged.
    gcnv_mappable_regions: String?

    // Path to a file containing ploidy priors table.
    gcnv_ploidy_priors: String?

    // Path to segmental-duplication track in .bed or .bed.gz format. Overlapping intervals must be merged.
    gcnv_segmental_duplications: String?

    // Path to directory for target bed file.
    gcnv_target_bed: String?

    // Path to directory for target interval_list file.
    gcnv_target_interval_list: String?

    // Path to GENS interval list file
    gens_interval_list: String?

    // Path to target bed file
    mutect2_target_bed: String?

    // ---- CNVkit options ----

    // Path to a gene annotation file used to label the CNVkit target regions.
    cnvkit_annotate: String?

    // Sequencing method used by CNVkit batch.
    cnvkit_method: String = 'wgs'

    // Name for panel of normals.
    cnvkit_pon_name: String = 'cnvkit'

    // Path to directory for target file.
    cnvkit_targets: String?

    // ---- GENS options ----

    // GENS panel of normals analysis type ('srs' or 'lrs').
    gens_analysis_type: String = 'srs'

    // Length (in bp) of the bins. If zero, no binning will be performed.
    gens_bin_length: Integer = 100

    // Maximum chunk size when writing the HDF5 file
    gens_maximum_chunk_size: Integer = 167772150

    // Minimum interval median percentile for gatk CreateReadCountPanelOfNormals
    gens_min_interval_median_percentile: Float = 5.0

    // Run mosdepth with `--fast-mode` when computing long-read coverage ('lrs').
    gens_mosdepth_fast_mode: Boolean = true

    // Name for panel of normals.
    gens_pon_name: String = 'gens'

    // Output file format for count data
    gens_readcount_format: String = 'HDF5'

    // ---- Germlinecnvcaller options ----

    // Specifies which analysis type for the pipeline- either 'wgs' or 'wes'.
    gcnv_analysis_type: String = 'wgs'

    // Length (in bp) of the bins. If zero, no binning will be performed.
    gcnv_bin_length: Integer = 1000

    // Length (in bp) of the padding regions on each side of the intervals.
    gcnv_padding: Integer = 0

    // Name for panel of normals.
    gcnv_model_name: String = 'germlinecnvcaller'

    // Output file format for count data
    gcnv_readcount_format: String = 'HDF5'

    // When scattering with this argument, each of the resultant files will (ideally) have this amount of interval-counts.
    gcnv_scatter_content: Integer = 5000

    // ---- Mutect2 options ----

    // Number of intervals.
    mutect2_intervals_num: Integer = 20

    // Name for panel of normals.
    mutect2_pon_name: String = 'mutect2'

    // ---- Institutional config options ----

    // Git commit id for Institutional configs.
    custom_config_version: String = 'master'

    // Base directory for Institutional configs.
    custom_config_base: String = 'https://raw.githubusercontent.com/nf-core/configs/master'

    // Institutional config name.
    config_profile_name: String?

    // Institutional config description.
    config_profile_description: String?

    // Institutional config contact information.
    config_profile_contact: String?

    // Institutional config URL link.
    config_profile_url: String?

    // ---- Generic options ----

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

    // Base URL or local path to location of modules test dataset files
    modules_testdata_base_path: String = 'https://raw.githubusercontent.com/nf-core/test-datasets/'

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

    // ---- Set in config, not in the schema ----

    // Genome references, keyed by --genome, set in config
    genomes: Map = [:]
}

workflow {

    main:
    def dict                        = resolveReference(params.dict,                        'dict')
    def fai                         = resolveReference(params.fai,                         'fai')
    def fasta                       = resolveReference(params.fasta,                       'fasta')
    def gcnv_exclude_bed            = resolveReference(params.gcnv_exclude_bed,            'gcnv_exclude_bed')
    def gcnv_exclude_interval_list  = resolveReference(params.gcnv_exclude_interval_list,  'gcnv_exclude_interval_list')
    def gcnv_mappable_regions       = resolveReference(params.gcnv_mappable_regions,       'gcnv_mappable_regions')
    def gcnv_ploidy_priors          = resolveReference(params.gcnv_ploidy_priors,          'gcnv_ploidy_priors')
    def gcnv_segmental_duplications = resolveReference(params.gcnv_segmental_duplications, 'gcnv_segmental_duplications')
    def gcnv_target_bed             = resolveReference(params.gcnv_target_bed,             'gcnv_target_bed')
    def gcnv_target_interval_list   = resolveReference(params.gcnv_target_interval_list,   'gcnv_target_interval_list')
    def gens_interval_list          = resolveReference(params.gens_interval_list,          'gens_interval_list')
    def mutect2_target_bed          = resolveReference(params.mutect2_target_bed,          'mutect2_target_bed')
    // Define list of tools to run
    def tools = defineToolsList(params.tools)

    // SUBWORKFLOW: Run initialisation tasks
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
        tools,
        params.cnvkit_annotate,
        params.cnvkit_method,
        params.cnvkit_pon_name,
        params.cnvkit_targets,
        params.gcnv_model_name,
        params.gens_pon_name,
        params.mutect2_pon_name,
        params.genome,
        params.genomes,
    )

    PREPARE_GENOME(
        tools,
        params.cnvkit_annotate,
        params.cnvkit_targets,
        dict,
        fai,
        fasta,
        gcnv_exclude_bed,
        gcnv_exclude_interval_list,
        gcnv_mappable_regions,
        gcnv_ploidy_priors,
        gcnv_segmental_duplications,
        gcnv_target_bed,
        gcnv_target_interval_list,
        gens_interval_list,
        params.mutect2_intervals_num,
        mutect2_target_bed,
    )

    // WORKFLOW: Run main workflow
    NFCORE_CREATEPANELREFS(
        PIPELINE_INITIALISATION.out.samplesheet,
        tools,
        params.cnvkit_pon_name,
        params.gcnv_model_name,
        params.gcnv_analysis_type,
        params.gens_analysis_type,
        params.gens_pon_name,
        params.mutect2_pon_name,
        PREPARE_GENOME.out.cnvkit_targets,
        PREPARE_GENOME.out.dict,
        PREPARE_GENOME.out.fai,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.gcnv_exclude_bed,
        PREPARE_GENOME.out.gcnv_exclude_interval_list,
        PREPARE_GENOME.out.gcnv_mappable_regions,
        PREPARE_GENOME.out.gcnv_ploidy_priors,
        PREPARE_GENOME.out.gcnv_segmental_duplications,
        PREPARE_GENOME.out.gcnv_target_bed,
        PREPARE_GENOME.out.gcnv_target_interval_list,
        PREPARE_GENOME.out.gens_interval_list,
        PREPARE_GENOME.out.intervals_num,
        PREPARE_GENOME.out.mutect2_target_bed,
    )

    def collated_versions = softwareVersionsToYAML(
        softwareVersions: channel.topic("versions"),
        nextflowVersion: workflow.nextflow.version,
    ).collectFile(
        storeDir: "${params.outdir}/pipeline_info",
        name: 'nf_core_' + 'createpanelrefs_software_' + 'mqc_' + 'versions.yml',
        sort: true,
        newLine: true,
    )

    def collated_reports = channel.topic("multiqc_files")
        .map { _meta, _process, _tool, reports -> reports }

    // MODULE: MultiQC
    // Present summary of reads, alignment, duplicates, BSQR stats for all samples as well as workflow summary/parameters as single report
    def multiqc_report = channel.empty()

    // MULTIQC
    def multiqc_files = channel.empty()

    multiqc_files = multiqc_files.mix(collated_versions)
    multiqc_files = multiqc_files.mix(collated_reports)

    def summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    def workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))
    def multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    // MultiQC runs after this collect, so its version never reaches the topic
    def methods_description = channel.topic("versions")
        .collect(flat: false)
        .map { versions ->
            methodsDescriptionText(
                multiqc_custom_methods_description.toString(),
                citationsOnTheFly(
                    versions,
                    files("${projectDir}/modules/**/meta.yml").collect { path -> path.toString() },
                    ['multiqc'],
                ),
            )
        }

    multiqc_files = multiqc_files.mix(workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    multiqc_files = multiqc_files.mix(methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        multiqc_files.flatten().collect().map { files ->
            [
                [id: 'createpanelrefs'],
                files,
                params.multiqc_config
                    ? file(params.multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList()

    // SUBWORKFLOW: Run completion tasks
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        MULTIQC.out.report.toList(),
    )

    publish:
    multiqc                       = MULTIQC.out.data.mix(MULTIQC.out.plots, MULTIQC.out.report)
    cnvkit_bed                    = NFCORE_CREATEPANELREFS.out.cnvkit_bed
    cnvkit_out                    = NFCORE_CREATEPANELREFS.out.cnvkit_out
    fasta_refs                    = PREPARE_GENOME.out.dict.mix(PREPARE_GENOME.out.fai)
    gatk4_genomicsdb              = NFCORE_CREATEPANELREFS.out.gatk4_genomicsdb
    gatk4_mutect2                 = NFCORE_CREATEPANELREFS.out.gatk4_mutect2
    gatk4_mutect2_bed             = PREPARE_GENOME.out.mutect2_target_bed
    gatk4_pon                     = NFCORE_CREATEPANELREFS.out.gatk4_pon
    gens_intervals                = NFCORE_CREATEPANELREFS.out.gens_bed.mix(PREPARE_GENOME.out.gens_interval_list)
    gens_pon                      = NFCORE_CREATEPANELREFS.out.gens_pon
    gens_read_counts              = NFCORE_CREATEPANELREFS.out.gens_read_counts
    germlinecnvcaller_cnv         = NFCORE_CREATEPANELREFS.out.germlinecnvcaller_cnv
    germlinecnvcaller_ploidy      = NFCORE_CREATEPANELREFS.out.germlinecnvcaller_ploidy_model
    germlinecnvcaller_read_counts = NFCORE_CREATEPANELREFS.out.germlinecnvcaller_read_counts
}

output {
    multiqc {
        path "reports/multiqc"
    }
    cnvkit_bed {
        path { _meta, file ->
            file >> "references/cnvkit/"
        }
    }
    cnvkit_out {
        path { _meta, file ->
            file >> "cnvkit/"
        }
    }
    fasta_refs {
        path "references/"
    }
    gatk4_genomicsdb {
        path { _meta, file ->
            file >> "gatk4/genomicsdb/"
        }
    }
    gatk4_mutect2 {
        path { _meta, file ->
            file >> "gatk4/mutect2/"
        }
    }
    gatk4_mutect2_bed {
        path "references/mutect2/"
    }
    gatk4_pon {
        path { _meta, file ->
            file >> "gatk4/createsomaticpanelofnormals/"
        }
    }
    gens_intervals {
        path "references/gens/"
    }
    gens_pon {
        path { _meta, file ->
            file >> "gens/createreadcountpanelofnormals/"
        }
    }
    gens_read_counts {
        path { _meta, file ->
            file >> "gens/readcounts/"
        }
    }
    germlinecnvcaller_cnv {
        path { _meta, file ->
            file >> "germlinecnvcaller/germlinecnvcaller/"
        }
    }
    germlinecnvcaller_ploidy {
        path { _meta, file ->
            file >> "germlinecnvcaller/determinecontigploidy/"
        }
    }
    germlinecnvcaller_read_counts {
        path { _meta, file ->
            file >> "germlinecnvcaller/readcounts/"
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

// WORKFLOW: Run main analysis pipeline depending on type of input
workflow NFCORE_CREATEPANELREFS {
    take:
    samplesheet // channel: samplesheet read in from --input
    tools // list: tools to run
    cnvkit_pon_name // string: name of cnvkit pon
    gcnv_model_name // string: name of gcnv model
    gcnv_analysis_type // string: type of analysis for germlinecnvcaller ('wes' or 'wgs')
    gens_analysis_type // string: type of analysis for gens pon ('lrs' or 'srs')
    gens_pon_name // string: name of gens pon
    mutect2_pon_name // string: name of mutect2 pon
    cnvkit_targets // channel: [meta, cnvkit_targets]
    dict // channel: [meta, dict]
    fai // channel: [meta, fai]
    fasta // channel: [meta, fasta]
    gcnv_exclude_bed // channel: [meta, gcnv_exclude_bed]
    gcnv_exclude_interval_list // channel: [meta, gcnv_exclude_interval_list]
    gcnv_mappable_regions // channel: [meta, gcnv_mappable_regions]
    gcnv_ploidy_priors // channel: [meta, gcnv_ploidy_priors]
    gcnv_segmental_duplications // channel: [meta, gcnv_segmental_duplications]
    gcnv_target_bed // channel: [meta, gcnv_target_bed]
    gcnv_target_interval_list // channel: [meta, gcnv_target_interval_list]
    gens_interval_list // channel: [meta, gens_interval_list]
    intervals_num
    mutect2_target_bed // channel: [meta, mutect2_target_bed]

    main:
    // WORKFLOW: Run pipeline
    CREATEPANELREFS(
        samplesheet,
        tools,
        cnvkit_pon_name,
        gcnv_model_name,
        gcnv_analysis_type,
        gens_analysis_type,
        gens_pon_name,
        mutect2_pon_name,
        cnvkit_targets,
        dict,
        fai,
        fasta,
        gcnv_exclude_bed,
        gcnv_exclude_interval_list,
        gcnv_mappable_regions,
        gcnv_ploidy_priors,
        gcnv_segmental_duplications,
        gcnv_target_bed,
        gcnv_target_interval_list,
        gens_interval_list,
        intervals_num,
        mutect2_target_bed,
    )

    emit:
    cnvkit_bed                     = CREATEPANELREFS.out.cnvkit_bed
    cnvkit_out                     = CREATEPANELREFS.out.cnvkit_out
    gatk4_genomicsdb               = CREATEPANELREFS.out.gatk4_genomicsdb
    gatk4_mutect2                  = CREATEPANELREFS.out.gatk4_mutect2
    gatk4_pon                      = CREATEPANELREFS.out.gatk4_pon
    gens_bed                       = CREATEPANELREFS.out.gens_bed
    gens_pon                       = CREATEPANELREFS.out.gens_pon
    gens_read_counts               = CREATEPANELREFS.out.gens_read_counts
    germlinecnvcaller_cnv          = CREATEPANELREFS.out.germlinecnvcaller_cnv
    germlinecnvcaller_ploidy_model = CREATEPANELREFS.out.germlinecnvcaller_ploidy_model
    germlinecnvcaller_read_counts  = CREATEPANELREFS.out.germlinecnvcaller_read_counts
}

// Resolve a reference param: 'false' turns it off, unset (null) falls back to the --genome attribute
def resolveReference(String value, String name) {
    return value == 'false' ? null : (value ?: getGenomeAttribute(name))
}
