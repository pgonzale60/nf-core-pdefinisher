#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/pdefinisher
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/pdefinisher
    Website: https://nf-co.re/pdefinisher
    Slack  : https://nfcore.slack.com/channels/pdefinisher
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { PDEFINISHER             } from './workflows/pdefinisher'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_pdefinisher_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_pdefinisher_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_PDEFINISHER {

    take:
    samplesheet // channel: samplesheet read in from --input

    main:

    //
    // WORKFLOW: Run pipeline
    //
    PDEFINISHER (
        samplesheet,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )

    emit:
    curated_fasta              = PDEFINISHER.out.curated_fasta
    curated_agp                = PDEFINISHER.out.curated_agp
    components_fasta           = PDEFINISHER.out.components_fasta
    mitochondrial_fasta        = PDEFINISHER.out.mitochondrial_fasta
    graph_evidence             = PDEFINISHER.out.graph_evidence
    end_ledger                 = PDEFINISHER.out.end_ledger
    bam_evidence               = PDEFINISHER.out.bam_evidence
    summary_md                 = PDEFINISHER.out.summary_md
    summary_tsv                = PDEFINISHER.out.summary_tsv
    summary_json               = PDEFINISHER.out.summary_json
    multiqc_report             = PDEFINISHER.out.multiqc_report // channel: /path/to/multiqc_report.html
    versions                   = PDEFINISHER.out.versions
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
        true,
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_PDEFINISHER (
        PIPELINE_INITIALISATION.out.samplesheet
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_PDEFINISHER.out.multiqc_report
    )

    publish:
    curated_fasta              = NFCORE_PDEFINISHER.out.curated_fasta
    curated_agp                = NFCORE_PDEFINISHER.out.curated_agp
    components_fasta           = NFCORE_PDEFINISHER.out.components_fasta
    mitochondrial_fasta        = NFCORE_PDEFINISHER.out.mitochondrial_fasta
    graph_evidence             = NFCORE_PDEFINISHER.out.graph_evidence
    end_ledger                 = NFCORE_PDEFINISHER.out.end_ledger
    bam_evidence               = NFCORE_PDEFINISHER.out.bam_evidence
    summary_md                 = NFCORE_PDEFINISHER.out.summary_md
    summary_tsv                = NFCORE_PDEFINISHER.out.summary_tsv
    summary_json               = NFCORE_PDEFINISHER.out.summary_json
    multiqc_report             = NFCORE_PDEFINISHER.out.multiqc_report
    versions                   = NFCORE_PDEFINISHER.out.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW OUTPUT PUBLISHING (NEXTFLOW 26+)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/


output {
    curated_fasta {
        path { meta, _file -> PdePublish.pathFor(params, meta, "curated_assembly") }
        mode params.publish_dir_mode
    }
    curated_agp {
        path { meta, _file -> PdePublish.pathFor(params, meta, "curated_assembly") }
        mode params.publish_dir_mode
    }
    components_fasta {
        path { meta, _file -> PdePublish.pathFor(params, meta, "curated_assembly") }
        mode params.publish_dir_mode
    }
    mitochondrial_fasta {
        path { meta, _file -> PdePublish.pathFor(params, meta, "mitochondrial_assembly") }
        mode params.publish_dir_mode
    }
    graph_evidence {
        path { meta, _directory -> PdePublish.pathFor(params, meta, "curated_assembly/${meta.id}") }
        mode params.publish_dir_mode
    }
    end_ledger {
        path { meta, _file -> PdePublish.pathFor(params, meta, "end_ledger") }
        mode params.publish_dir_mode
    }
    bam_evidence {
        path { meta, _file -> PdePublish.pathFor(params, meta, "bam_evidence") }
        mode params.publish_dir_mode
    }
    // Cohort-level outputs:
    summary_md {
        path { Object[] _args -> "curation_summary" }
        mode params.publish_dir_mode
    }
    summary_tsv {
        path { Object[] _args -> "curation_summary" }
        mode params.publish_dir_mode
    }
    summary_json {
        path { Object[] _args -> "curation_summary" }
        mode params.publish_dir_mode
    }
    // Pipeline info outputs:
    multiqc_report {
        path { "pipeline_info" }
        mode params.publish_dir_mode
    }
    versions {
        path { "pipeline_info" }
        mode params.publish_dir_mode
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
