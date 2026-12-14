/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { PDE_RECONNAISSANCE     } from '../subworkflows/local/pde_reconnaissance/main'
include { GRAPH_PREREQUISITES    } from '../subworkflows/local/graph_prerequisites/main'
include { GRAPH_ONT_ALIGNMENT    } from '../subworkflows/local/graph_ont_alignment/main'
include { GFAPDEFINISHER         } from '../modules/local/gfapdefinisher/main'
include { CURATIONSUMMARY        } from '../modules/local/curationsummary/main'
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

    def samples = ch_samplesheet.branch { meta, _assembly, _bam, _bai ->
        graph: meta.graph_inputs
        aligned: true
    }
    def graph_samples = samples.graph.map { meta, assembly, bam, _bai ->
        def inputs = meta.graph_inputs
        def delivery_meta = meta.findAll { key, _value -> key != 'graph_inputs' }
        tuple(delivery_meta, assembly, file(inputs.gfa, checkIfExists: true), inputs, bam)
    }

    def end_clusters_config = file(params.telomere_end_clusters_config, checkIfExists: true)
    def cluster_script      = file("${projectDir}/scripts/telomere_end_clusters.py", checkIfExists: true)

    GRAPH_PREREQUISITES(
        graph_samples,
        end_clusters_config,
        cluster_script
    )

    // Whole-genome ONT alignment runs in dedicated multi-CPU tasks; GFAPDEFINISHER only reads PAFs.
    GRAPH_ONT_ALIGNMENT(graph_samples)

    def graph_input = graph_samples
        .map { delivery_meta, assembly, gfa, inputs, bam ->
            def raw_gfa = inputs.raw_gfa ? file(inputs.raw_gfa, checkIfExists: true) : []
            def trailing_paths = ['ont_reads', 'hifi_reads', 'graph_recipe', 'hifi_patch_approvals', 'graph_approvals']
                .collect { key -> inputs[key] ? file(inputs[key], checkIfExists: true) : [] }
            tuple(delivery_meta.id, !!bam, delivery_meta, assembly, gfa, raw_gfa, trailing_paths)
        }
        .join(GRAPH_PREREQUISITES.out.resolved, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .join(GRAPH_ONT_ALIGNMENT.out.pafs, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .map { id, has_bam, delivery_meta, assembly, gfa, raw_gfa, trailing_paths, end_archive, tiara, barrnap, ont_paf, raw_ont_paf ->
            def inputs_for_sample = [delivery_meta, assembly, gfa, end_archive, raw_gfa, tiara, barrnap, ont_paf, raw_ont_paf] + trailing_paths
            tuple(id, has_bam, inputs_for_sample)
        }

    def aligned_samples = ch_samplesheet
        .filter { _meta, _assembly, bam, _bai -> bam }
        .map { meta, assembly, bam, bai ->
            // A curation approval changes delivery only. Reuse the upstream BAM resolver tasks on resume.
            def graph_inputs = meta.graph_inputs
            def approval_keys = ['hifi_patch_approvals', 'graph_approvals']
            def evidence_meta = graph_inputs?.keySet()?.any { it in approval_keys }
                ? meta + [graph_inputs: graph_inputs.findAll { key, _path -> !(key in approval_keys) }]
                : meta
            tuple(evidence_meta, assembly, bam, bai)
        }
    ch_assembly = aligned_samples.map { meta, assembly, _bam, _bai -> tuple(meta, assembly) }
    ch_bam      = aligned_samples.map { meta, _assembly, bam, bai  -> tuple(meta, bam, bai) }

    //
    // SUBWORKFLOW: BAM-route evidence (GRS segmentation, softclips, telomeric junctions). No FASTA is edited.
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

    // Graph-route delivery no longer receives BAM-route proposals: walker extensions, rDNA cassettes and gap payloads are gone.
    def graph_with_bam = channel.empty()
    def graph_only = graph_input
        .map { _id, _has_bam, inputs -> inputs + [[], [], [], []] }
    GFAPDEFINISHER(
        graph_only.mix(graph_with_bam),
        file("${projectDir}/scripts/gfapdefinisher_handoff.py", checkIfExists: true),
        file("${projectDir}/scripts/package_reviewed_assembly.py", checkIfExists: true),
        file("${projectDir}/scripts/curation_edit_plan.py", checkIfExists: true),
        file("${projectDir}/scripts/approved_hifi_patches.py", checkIfExists: true),
        file("${projectDir}/scripts/approved_gap_edits.py", checkIfExists: true),
        file("${projectDir}/modules/local/curationevaluator/resources/usr/lib/final_assessment.py", checkIfExists: true),
        file("${projectDir}/scripts/auto_approve.py", checkIfExists: true),
        file("${projectDir}/scripts/read_fallback.py", checkIfExists: true),
        file("${projectDir}/scripts/duplication_audit.py", checkIfExists: true),
        file(params.auto_approve_policy, checkIfExists: true),
        params.gfapdefinisher,
        params.auto_approve,
    )

    //
    // MODULE: Cohort-level Curation Summary across the graph-route assessments
    //
    ch_summary_input = GFAPDEFINISHER.out.assessment
        .map { _meta, f -> f }
        .toList()
        .filter { assessments -> assessments }
        .map { assessments -> tuple([ id: 'cohort' ], [], assessments, []) }

    CURATIONSUMMARY (
        ch_summary_input
    )
    ch_versions = ch_versions.mix(CURATIONSUMMARY.out.versions_summary)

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
        ch_multiqc_files.flatten().collect().map { files -> [files] }
            .combine(samples.aligned.map { _meta, _assembly, _bam, _bai -> true }.first())
            .map { files, _run_legacy_report ->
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
    curated_fasta              = GFAPDEFINISHER.out.curated_fasta
    curated_agp                = GFAPDEFINISHER.out.curated_agp
    components_fasta           = GFAPDEFINISHER.out.components_fasta
    mitochondrial_fasta        = GFAPDEFINISHER.out.mitochondrial_fasta
    graph_evidence             = GFAPDEFINISHER.out.evidence
    bam_evidence               = ch_bam_evidence
    summary_md                 = CURATIONSUMMARY.out.summary_md
    summary_tsv                = CURATIONSUMMARY.out.summary_tsv
    summary_json               = CURATIONSUMMARY.out.summary_json
    multiqc_report             = MULTIQC.out.report.map { _meta, report -> [report] }.toList()
    versions                   = ch_collated_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
