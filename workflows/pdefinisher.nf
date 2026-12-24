/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PDE_RECONNAISSANCE     } from '../subworkflows/local/pde_reconnaissance/main'
include { END_LEDGER             } from '../subworkflows/local/end_ledger/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText ; paramsSummaryMap } from '../subworkflows/local/utils_nfcore_pdefinisher_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PDEFINISHER {

    take:
    ch_samplesheet // channel: [ val(meta), path(assembly), path(bam), path(bai) ]
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions      = channel.empty()
    def ch_multiqc_files = channel.empty()

    ch_assembly = ch_samplesheet.map { meta, assembly, _bam, _bai -> tuple(meta, assembly) }
    ch_bam      = ch_samplesheet.map { meta, _assembly, bam, bai  -> tuple(meta, bam, bai) }

    //
    // SUBWORKFLOW: assembly-wide evidence (GRS segmentation, softclips, telomeric junctions). No FASTA is edited.
    //
    def val_telomere_repeat = params.telomere_repeat ?: 'TTAGGC'
    def val_chromosomes     = params.chromosomes ?: ''

    PDE_RECONNAISSANCE (
        ch_assembly,
        ch_bam,
        val_telomere_repeat,
        val_chromosomes
    )

    def ch_bam_evidence = PDE_RECONNAISSANCE.out.pde_segments_bed
        .mix(
            PDE_RECONNAISSANCE.out.grs_summary_tsv,
            PDE_RECONNAISSANCE.out.fissions_tsv,
            PDE_RECONNAISSANCE.out.grs_quantized_bed,
            PDE_RECONNAISSANCE.out.class_regions_bed,
            PDE_RECONNAISSANCE.out.class_regions_csi,
            PDE_RECONNAISSANCE.out.delfies_bed,
            PDE_RECONNAISSANCE.out.mosdepth_summary,
            PDE_RECONNAISSANCE.out.terminal_softclips,
            PDE_RECONNAISSANCE.out.terminal_ends_summary,
            PDE_RECONNAISSANCE.out.teloclip_overhangs,
            PDE_RECONNAISSANCE.out.telo_junction_json,
            PDE_RECONNAISSANCE.out.telo_junction_tsv
        )

    //
    // SUBWORKFLOW: Per-end evidence ledger against the input assembly
    //
    END_LEDGER (
        ch_assembly,
        ch_bam,
        PDE_RECONNAISSANCE.out.telomeric_reads,
        file("${projectDir}/assets/end_ledger_policy.json", checkIfExists: true),
        val_telomere_repeat
    )

    //
    // Collate and save software versions
    //
    def all_raw_versions = ch_versions
        .mix(channel.topic("versions"))
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = all_raw_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(all_raw_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'pdefinisher_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'pdefinisher'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    end_ledger                 = END_LEDGER.out.ledger
    bam_evidence               = ch_bam_evidence
    multiqc_report             = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    versions                   = ch_collated_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
