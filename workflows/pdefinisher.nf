/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { AUTOMATED_PDE_CURATION } from '../subworkflows/local/automated_pde_curation/main'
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
    // SUBWORKFLOW: Run end-to-end Automated PDE Curation
    //
    def policy_file = file(params.curation_policy ?: "${projectDir}/assets/curation_policy.json", checkIfExists: true)

    def val_telomere_repeat = params.telomere_repeat ?: 'TTAGGC'
    def val_chromosomes     = params.chromosomes ?: ''

    AUTOMATED_PDE_CURATION (
        ch_assembly,
        ch_bam,
        policy_file,
        val_telomere_repeat,
        val_chromosomes
    )
    ch_versions = ch_versions.mix(AUTOMATED_PDE_CURATION.out.versions)

    def graph_with_bam = graph_input
        .filter { _id, has_bam, _inputs -> has_bam }
        .join(AUTOMATED_PDE_CURATION.out.graph_read_proposals, failOnMismatch: true, failOnDuplicate: true)
        .map { _id, _has_bam, inputs, manifests, patches, extensions, cassettes -> inputs + [manifests, patches, extensions, cassettes] }
    def graph_only = graph_input
        .filter { _id, has_bam, _inputs -> !has_bam }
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
    // MODULE: Cohort-level Curation Summary across all processed samples
    //
    ch_all_scorecards   = AUTOMATED_PDE_CURATION.out.scorecard_json.map { _meta, f -> f }.toList().map { files -> [files] }
    ch_all_assessments  = GFAPDEFINISHER.out.assessment.map { _meta, f -> f }.toList().map { files -> [files] }
    ch_all_validations  = AUTOMATED_PDE_CURATION.out.validation_json.map { _meta, f -> f }.toList().map { files -> [files] }

    // Wrap each list so combine() keeps the three file lists separate instead of flattening them.
    ch_summary_input = ch_all_scorecards
        .combine(ch_all_assessments)
        .combine(ch_all_validations)
        .filter { scorecards, assessments, _validations -> scorecards || assessments }
        .map { scorecards, assessments, validations ->
            tuple([ id: 'cohort' ], scorecards, assessments, validations)
        }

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
    curated_fasta              = AUTOMATED_PDE_CURATION.out.curated_fasta.mix(GFAPDEFINISHER.out.curated_fasta)
    curated_agp                = AUTOMATED_PDE_CURATION.out.curated_agp.mix(GFAPDEFINISHER.out.curated_agp)
    components_fasta           = AUTOMATED_PDE_CURATION.out.components_fasta.mix(GFAPDEFINISHER.out.components_fasta)
    mitochondrial_fasta        = AUTOMATED_PDE_CURATION.out.mitochondrial_fasta.mix(GFAPDEFINISHER.out.mitochondrial_fasta)
    graph_evidence             = GFAPDEFINISHER.out.evidence
    segregated_fastas          = AUTOMATED_PDE_CURATION.out.segregated_fastas
    curation_audit             = AUTOMATED_PDE_CURATION.out.curation_audit
    curated_pde_segments       = AUTOMATED_PDE_CURATION.out.curated_pde_segments
    curated_repeats            = AUTOMATED_PDE_CURATION.out.curated_repeats
    blueprint_json             = AUTOMATED_PDE_CURATION.out.blueprint_json
    blueprint_md               = AUTOMATED_PDE_CURATION.out.blueprint_md
    scorecard_json             = AUTOMATED_PDE_CURATION.out.scorecard_json
    report_md                  = AUTOMATED_PDE_CURATION.out.report_md
    validation_json            = AUTOMATED_PDE_CURATION.out.validation_json
    validation_md              = AUTOMATED_PDE_CURATION.out.validation_md
    curated_bam                = AUTOMATED_PDE_CURATION.out.curated_bam
    curated_bai                = AUTOMATED_PDE_CURATION.out.curated_bai
    best_core_motif            = AUTOMATED_PDE_CURATION.out.best_core_motif
    core_motif_metrics_json    = AUTOMATED_PDE_CURATION.out.core_motif_metrics_json
    grid_summary_tsv           = AUTOMATED_PDE_CURATION.out.grid_summary_tsv
    best_auxiliary_motif       = AUTOMATED_PDE_CURATION.out.best_auxiliary_motif
    bipartite_spacing_tsv      = AUTOMATED_PDE_CURATION.out.bipartite_spacing_tsv
    motif_discovery_report_md  = AUTOMATED_PDE_CURATION.out.motif_discovery_report_md
    fimo_genome_hits           = AUTOMATED_PDE_CURATION.out.fimo_genome_hits
    fimo_annotated_hits        = AUTOMATED_PDE_CURATION.out.fimo_annotated_hits
    motif_distribution_summary = AUTOMATED_PDE_CURATION.out.motif_distribution_summary
    motif_distribution_report  = AUTOMATED_PDE_CURATION.out.motif_distribution_report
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
