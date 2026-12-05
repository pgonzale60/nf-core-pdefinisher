//
// SUBWORKFLOW: AUTOMATED_PDE_CURATION
// Master End-to-End Orchestrator for Sanger Automated PDE Curation
//
// Chains:
// Module 1: Reconnaissance
// Module 2: Synthesis (Blueprint)
// Module 3: Resolution Engines (A: Gap, B: Telomere, C: rDNA)
// Module 4: Assembly Surgery & AGP Validation
// Module 5: Post-Surgery Evaluation & Impact Scorecard
//

include { PDE_RECONNAISSANCE; primaryUnitig } from '../pde_reconnaissance/main'
include { BGZIPFASTA          } from '../../../modules/local/bgzipfasta/main'
include { CURATIONSYNTHESIS   } from '../../../modules/local/curationsynthesis/main'
include { CURATION_RESOLUTION  } from '../curation_resolution/main'
include { ASSEMBLY_SURGERY     } from '../assembly_surgery/main'
include { CURATION_EVALUATION  } from '../curation_evaluation/main'
include { CURATION_VALIDATION  } from '../curation_validation/main'
include { PDE_MOTIF_DISCOVERY  } from '../pde_motif_discovery/main'

// Preserve the input sample even when an optional assembly or alignment was unavailable.
def optionalEvidence(ch_assembly, ch_evidence) {
    // Keep the assembly path in the join so a left-only remainder stays a tuple.
    ch_assembly.join(ch_evidence, by: 0, remainder: true, failOnDuplicate: true)
        .map { meta, _fasta, evidence -> tuple(meta, evidence ?: []) }
}

def surgeryInputs(channel) {
    channel.filter { row -> !row[0].graph_inputs }
}

workflow AUTOMATED_PDE_CURATION {

    take:
    ch_assembly         // channel: [ val(meta), path(assembly_fasta) ]
    ch_bam              // channel: [ val(meta), path(bam), path(bai) ]
    policy_file         // path: curation_policy.json
    val_telomere_repeat // val: e.g. 'TTAGGC'
    val_chromosomes     // val: e.g. 'I,II,III,IV,V,X'

    main:
    ch_versions = Channel.empty()

    // =========================================================================
    // MODULE 1: PDE RECONNAISSANCE
    // =========================================================================
    PDE_RECONNAISSANCE (
        ch_assembly,
        ch_bam,
        val_telomere_repeat,
        val_chromosomes
    )

    // =========================================================================
    // MODULE 2: CURATION SYNTHESIS (BLUEPRINT)
    // =========================================================================
    ch_unplaced_paf = optionalEvidence(ch_assembly, PDE_RECONNAISSANCE.out.unplaced_paf)
    ch_telo_paf = optionalEvidence(ch_assembly, PDE_RECONNAISSANCE.out.telo_paf)

    ch_s1  = ch_assembly.map { meta, fasta -> [ meta.id, meta, fasta ] }
    ch_s2  = PDE_RECONNAISSANCE.out.grs_summary_tsv.map { meta, f -> [ meta.id, f ] }
    ch_s3  = PDE_RECONNAISSANCE.out.mosdepth_regions.map { meta, f -> [ meta.id, f ] }
    ch_s4  = PDE_RECONNAISSANCE.out.terminal_ends_summary.map { meta, f -> [ meta.id, f ] }
    ch_s5  = PDE_RECONNAISSANCE.out.terminal_softclips.map { meta, f -> [ meta.id, f ] }
    ch_s6  = PDE_RECONNAISSANCE.out.delfies_bed.map { meta, f -> [ meta.id, f ] }
    ch_s7  = PDE_RECONNAISSANCE.out.rdna_regions_bed.map { meta, f -> [ meta.id, f ] }
    ch_s8  = PDE_RECONNAISSANCE.out.barrnap_gff.map { meta, f -> [ meta.id, f ] }
    ch_s9  = ch_assembly.map { meta, _fasta -> [ meta.id, [] ] }
    ch_s10 = ch_unplaced_paf.map { meta, f -> [ meta.id, f ] }
    ch_s11 = PDE_RECONNAISSANCE.out.red_bed.map { meta, f -> [ meta.id, f ] }
    ch_s12 = ch_telo_paf.map { meta, f -> [ meta.id, f ] }
    ch_s13 = PDE_RECONNAISSANCE.out.gap_evidence_json.map { meta, f -> [ meta.id, f ] }
    ch_s14 = PDE_RECONNAISSANCE.out.telo_junction_json.map { meta, f -> [ meta.id, f ] }

    ch_synthesis_input = ch_s1
        .join(ch_s2, by: 0)
        .join(ch_s3, by: 0)
        .join(ch_s4, by: 0)
        .join(ch_s5, by: 0)
        .join(ch_s6, by: 0)
        .join(ch_s7, by: 0)
        .join(ch_s8, by: 0)
        .join(ch_s9, by: 0)
        .join(ch_s10, by: 0)
        .join(ch_s11, by: 0)
        .join(ch_s12, by: 0)
        .join(ch_s13, by: 0)
        .join(ch_s14, by: 0)
        .map { _id, meta, fasta, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14 ->
            [ meta, fasta, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14 ]
        }

    CURATIONSYNTHESIS (
        ch_synthesis_input,
        policy_file,
        val_telomere_repeat,
        val_chromosomes
    )
    ch_versions = ch_versions.mix(CURATIONSYNTHESIS.out.versions_synthesis)

    //
    // MODULE: BGZIPFASTA — normalise the assembly for the resolution engines.
    //
    // Assemblies arrive as plain gzip, which `samtools faidx` cannot index in any
    // directory ("Cannot index files compressed with gzip, please use bgzip") and which
    // the engines' text-mode fallback could not read either, so each engine used to
    // decompress the assembly into its own work directory just to resolve a region. Do it
    // once here instead. `remainder: true` keeps the sample in the channel even if bgzip
    // wrote no .gzi, so a missing index degrades to the engine's fallback rather than
    // silently dropping the sample from the pipeline.
    //
    BGZIPFASTA (
        ch_assembly
    )
    // The .gzi is not optional and there is no fallback: it is what makes the bgzipped
    // reference randomly accessible to the engines below. `remainder: true` keeps the
    // sample in the channel so a missing index is *reported* rather than silently
    // dropping the sample from the pipeline.
    //
    // The .fai travels with it. Without a staged .fai, the engines' `samtools faidx`
    // rebuilds both indexes in their task directory, and the .gzi write follows the
    // staged symlink into BGZIPFASTA's work directory. That rewrite changes the .gzi
    // mtime, so every later -resume misses the cache for both engines.
    //
    ch_indexed_assembly = BGZIPFASTA.out.fasta
        .join(BGZIPFASTA.out.gzi, by: 0, remainder: true)
        .join(BGZIPFASTA.out.fai, by: 0, remainder: true)
        .map { meta, fasta, gzi, fai ->
            if (!gzi || !fai) {
                error("BGZIPFASTA produced no .gzi/.fai for ${meta.id} (${fasta}). The resolution " +
                      "engines require an indexed reference and there is no fallback.")
            }
            tuple(meta, fasta, gzi, fai)
        }

    // =========================================================================
    // MODULE 3: CURATION RESOLUTION ENGINES (A, B, C)
    // =========================================================================
    // The reconnaissance's soft-clipped-read summary stays out of Module 3. It is consumed by
    // CURATIONSYNTHESIS and CURATION_EVALUATION, but the walker's optional profile slot expects a
    // PROFILE_TELOMERES table -- a different file, which this pipeline does not produce -- and handing
    // the summary over as one is how a unitig cap came to report an entire unitig as its extension.
    // A unitig's interval now travels on the Module 2 card as evidence.unitig_extension_region.

    ch_telo_primary = PDE_RECONNAISSANCE.out.telo_unitigs
        .map { meta, files -> tuple(meta, primaryUnitig(files, '.p_utg.fa')) }
        .filter { _meta, fasta -> fasta && (fasta.size() > 0 || workflow.stubRun) }
    ch_telo_unitigs = optionalEvidence(ch_assembly, ch_telo_primary)

    ch_rdna_fasta = optionalEvidence(ch_assembly, PDE_RECONNAISSANCE.out.rdna_assembly_fasta)
    ch_rdna_paf = optionalEvidence(ch_assembly, PDE_RECONNAISSANCE.out.rdna_assembly_paf)
    ch_rdna_primary_gfa = PDE_RECONNAISSANCE.out.rdna_assembly_gfa
        .map { meta, files -> tuple(meta, primaryUnitig(files, '.p_utg.gfa.gz')) }
        .filter { _meta, gfa -> gfa != null }
    ch_rdna_gfa = optionalEvidence(ch_assembly, ch_rdna_primary_gfa)
    ch_rdna_evidence = ch_rdna_fasta
        .join(ch_rdna_paf, by: 0)
        .join(ch_rdna_gfa, by: 0)
        .map { meta, fasta, paf, gfa -> tuple(meta, fasta, [], paf, gfa) }

    ch_gaps_bed      = PDE_RECONNAISSANCE.out.gaps_bed
    ch_policy_json   = ch_assembly.map { meta, _fasta -> [ meta, policy_file ] }

    CURATION_RESOLUTION (
        CURATIONSYNTHESIS.out.blueprint_json,
        ch_assembly,
        ch_bam,
        ch_gaps_bed,
        ch_policy_json,
        ch_telo_unitigs,
        ch_unplaced_paf,
        ch_rdna_evidence,
        ch_indexed_assembly,
        val_telomere_repeat
    )
    ch_versions = ch_versions.mix(CURATION_RESOLUTION.out.versions)

    ch_graph_read_proposals = CURATIONSYNTHESIS.out.blueprint_json
        .filter { meta, _blueprint -> meta.graph_inputs }
        .join(CURATION_RESOLUTION.out.gap_manifest.filter { meta, _manifest -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.walker_manifest.filter { meta, _manifest -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.rdna_manifest.filter { meta, _manifest -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.trans_manifest.filter { meta, _manifest -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.gap_patches.filter { meta, _patches -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.walker_patches.filter { meta, _extensions -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .join(CURATION_RESOLUTION.out.rdna_cassettes.filter { meta, _cassettes -> meta.graph_inputs }, failOnDuplicate: true, failOnMismatch: true)
        .map { meta, blueprint, gap, walker, rdna, trans, patches, extensions, cassettes ->
            tuple(meta.id, [blueprint, gap, walker, rdna, trans], patches, extensions, cassettes)
        }

    // =========================================================================
    // MODULE 4: ASSEMBLY SURGERY & AGP VALIDATION
    // =========================================================================
    ASSEMBLY_SURGERY (
        surgeryInputs(CURATIONSYNTHESIS.out.blueprint_json),
        surgeryInputs(ch_assembly),
        surgeryInputs(CURATION_RESOLUTION.out.gap_manifest),
        surgeryInputs(CURATION_RESOLUTION.out.gap_patches),
        surgeryInputs(CURATION_RESOLUTION.out.walker_manifest),
        surgeryInputs(CURATION_RESOLUTION.out.walker_patches),
        surgeryInputs(CURATION_RESOLUTION.out.rdna_manifest),
        surgeryInputs(CURATION_RESOLUTION.out.rdna_cassettes),
        surgeryInputs(CURATION_RESOLUTION.out.trans_manifest),
        surgeryInputs(PDE_RECONNAISSANCE.out.pde_segments_bed),
        surgeryInputs(PDE_RECONNAISSANCE.out.red_bed)
    )
    ch_versions = ch_versions.mix(ASSEMBLY_SURGERY.out.versions)
    // Delivery must fail on a missing sample instead of completing with an empty publish channel.
    ch_assembly_delivery = surgeryInputs(ch_assembly)
        .join(ASSEMBLY_SURGERY.out.curated_fasta, failOnMismatch: true, failOnDuplicate: true)
        .join(ASSEMBLY_SURGERY.out.curated_agp, failOnMismatch: true, failOnDuplicate: true)

    // =========================================================================
    // MODULE 5: POST-SURGERY EVALUATION & SCORECARD
    // =========================================================================
    CURATION_EVALUATION (
        surgeryInputs(ch_assembly),
        ASSEMBLY_SURGERY.out.curated_fasta,
        surgeryInputs(CURATIONSYNTHESIS.out.blueprint_json),
        ASSEMBLY_SURGERY.out.curated_agp,
        ASSEMBLY_SURGERY.out.audit,
        surgeryInputs(CURATION_RESOLUTION.out.gap_manifest),
        surgeryInputs(CURATION_RESOLUTION.out.walker_manifest),
        surgeryInputs(CURATION_RESOLUTION.out.rdna_manifest),
        surgeryInputs(PDE_RECONNAISSANCE.out.terminal_ends_summary),
        surgeryInputs(CURATION_RESOLUTION.out.trans_manifest),
        surgeryInputs(PDE_RECONNAISSANCE.out.red_bed),
        surgeryInputs(PDE_RECONNAISSANCE.out.gap_evidence_json),
        val_chromosomes
    )
    ch_versions = ch_versions.mix(CURATION_EVALUATION.out.versions)

    // =========================================================================
    // MODULE 6: POST-CURATION MAPPING & SNIFFLES VALIDATION
    // =========================================================================
    def ch_val_json = Channel.empty()
    def ch_val_md   = Channel.empty()
    def ch_val_bam  = Channel.empty()
    def ch_val_bai  = Channel.empty()

    if (!params.skip_validation) {
        ch_val_reads = surgeryInputs(ch_bam).map { meta, bam, _bai -> tuple(meta, bam) }
        CURATION_VALIDATION (
            ch_val_reads,
            ASSEMBLY_SURGERY.out.curated_fasta,
            ASSEMBLY_SURGERY.out.curated_agp,
            ASSEMBLY_SURGERY.out.audit
        )
        ch_versions = ch_versions.mix(CURATION_VALIDATION.out.versions)
        ch_val_json = CURATION_VALIDATION.out.validation_json
        ch_val_md   = CURATION_VALIDATION.out.validation_md
        ch_val_bam  = CURATION_VALIDATION.out.curated_bam
        ch_val_bai  = CURATION_VALIDATION.out.curated_bai
    }

    // =========================================================================
    // OPTIONAL: PDE BREAKPOINT MOTIF DISCOVERY (MEME, BIPARTITE & FIMO)
    // =========================================================================
    def ch_best_core_motif        = Channel.empty()
    def ch_core_metrics_json      = Channel.empty()
    def ch_grid_summary_tsv       = Channel.empty()
    def ch_best_aux_motif         = Channel.empty()
    def ch_bipartite_spacing_tsv  = Channel.empty()
    def ch_motif_report_md        = Channel.empty()
    def ch_fimo_hits              = Channel.empty()
    def ch_fimo_annotated         = Channel.empty()
    def ch_motif_distribution_tsv = Channel.empty()
    def ch_motif_distribution_md  = Channel.empty()

    if (params.run_motif_discovery) {
        def fimo_thresh = params.fimo_pvalue_threshold ?: 1e-4
        PDE_MOTIF_DISCOVERY (
            ch_assembly,
            PDE_RECONNAISSANCE.out.pde_segments_bed,
            PDE_RECONNAISSANCE.out.delfies_foci_s2g,
            fimo_thresh
        )
        ch_versions = ch_versions.mix(PDE_MOTIF_DISCOVERY.out.versions)

        ch_best_core_motif        = PDE_MOTIF_DISCOVERY.out.best_core_motif
        ch_core_metrics_json      = PDE_MOTIF_DISCOVERY.out.core_motif_metrics_json
        ch_grid_summary_tsv       = PDE_MOTIF_DISCOVERY.out.grid_summary_tsv
        ch_best_aux_motif         = PDE_MOTIF_DISCOVERY.out.best_auxiliary_motif
        ch_bipartite_spacing_tsv  = PDE_MOTIF_DISCOVERY.out.bipartite_spacing_tsv
        ch_motif_report_md        = PDE_MOTIF_DISCOVERY.out.discovery_report_md
        ch_fimo_hits              = PDE_MOTIF_DISCOVERY.out.fimo_genome_hits
        ch_fimo_annotated         = PDE_MOTIF_DISCOVERY.out.fimo_annotated_hits
        ch_motif_distribution_tsv = PDE_MOTIF_DISCOVERY.out.motif_distribution_summary
        ch_motif_distribution_md  = PDE_MOTIF_DISCOVERY.out.motif_distribution_report
    }

    emit:
    graph_read_proposals       = ch_graph_read_proposals
    blueprint_json             = CURATIONSYNTHESIS.out.blueprint_json
    blueprint_md               = CURATIONSYNTHESIS.out.blueprint_md
    curated_agp                = ch_assembly_delivery.map { meta, _input, _fasta, agp -> tuple(meta, agp) }
    curated_fasta              = ch_assembly_delivery.map { meta, _input, fasta, _agp -> tuple(meta, fasta) }
    components_fasta           = ASSEMBLY_SURGERY.out.components_fasta
    mitochondrial_fasta        = ASSEMBLY_SURGERY.out.mitochondrial_fasta
    segregated_fastas          = ASSEMBLY_SURGERY.out.segregated_fastas
    curation_audit             = ASSEMBLY_SURGERY.out.audit
    curated_pde_segments       = ASSEMBLY_SURGERY.out.curated_pde_segments
    curated_repeats            = ASSEMBLY_SURGERY.out.curated_repeats
    scorecard_json             = CURATION_EVALUATION.out.scorecard_json
    report_md                  = CURATION_EVALUATION.out.report_md
    validation_json            = ch_val_json
    validation_md              = ch_val_md
    curated_bam                = ch_val_bam
    curated_bai                = ch_val_bai
    best_core_motif            = ch_best_core_motif
    core_motif_metrics_json    = ch_core_metrics_json
    grid_summary_tsv           = ch_grid_summary_tsv
    best_auxiliary_motif       = ch_best_aux_motif
    bipartite_spacing_tsv      = ch_bipartite_spacing_tsv
    motif_discovery_report_md  = ch_motif_report_md
    fimo_genome_hits           = ch_fimo_hits
    fimo_annotated_hits        = ch_fimo_annotated
    motif_distribution_summary = ch_motif_distribution_tsv
    motif_distribution_report  = ch_motif_distribution_md
    versions                   = ch_versions
}
