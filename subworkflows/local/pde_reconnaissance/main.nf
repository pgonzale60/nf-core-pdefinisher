//
// SUBWORKFLOW: PDE_RECONNAISSANCE
// BAM-route evidence for Programmed DNA Elimination (PDE) assemblies: GRS segmentation
// (DELFIES, MOSDEPTH, IDENTIFYPUTATIVEGRS, MOSDEPTHQUANTIZE, SEGMENTQUANTIZED, MOSDEPTHCLASS)
// and chromosome-end evidence (SOFTCLIPENDS, TELOCLIP, telomeric junction profiling).
// Emits evidence only; no sequence is edited or generated.
//

include { DELFIES                } from '../../../modules/local/delfies/main'
include { MOSDEPTH               } from '../../../modules/nf-core/mosdepth/main'
include { BARRNAP                } from '../../../modules/local/barrnap/main'
include { EXTRACTTELOMERICREADS  } from '../../../modules/local/extracttelomericreads/main'
include { SOFTCLIPENDS           } from '../../../modules/local/softclipends/main'
include { TELOMERICJUNCTIONPROFILER } from '../../../modules/local/telomericjunctionprofiler/main'

include { RED                             } from '../../../modules/local/red/main'
include { IDENTIFYPUTATIVEGRS             } from '../../../modules/local/identifyputativegrs/main'
include { MOSDEPTHQUANTIZE               } from '../../../modules/local/mosdepthquantize/main'
include { MOSDEPTHCLASS                  } from '../../../modules/local/mosdepthclass/main'
include { GFASTATSGAPS                   } from '../../../modules/local/gfastatsgaps/main'
include { SEGMENTQUANTIZED               } from '../../../modules/local/segmentquantized/main'
include { TELOCLIP_EXTRACT              } from '../../../modules/local/teloclip/extract/main'

workflow PDE_RECONNAISSANCE {

    take:
    ch_assembly         // channel: [ val(meta), path(assembly) ]
    ch_bam              // channel: [ val(meta), path(bam), path(bai) ]
    val_telomere_repeat // string: Telomeric repeat motif string (e.g. 'TTAGGC')
    val_chromosomes     // string or list: e.g. 'I,II,III,IV,V,X'

    main:

    //
    // MODULE: RED — Repeat detection and masking across the entire assembly
    //
    RED (
        ch_assembly
    )

    //
    // MODULE: DELFIES — Somatic diminution breakpoint detection with neo-telomere addition
    //
    ch_delfies_input = ch_assembly
        .combine(ch_bam, by: 0)
        .map { meta, assembly, bam, bai ->
            tuple(meta, assembly, bam, bai)
        }

    DELFIES (
        ch_delfies_input
    )

    //
    // MODULE: MOSDEPTH — 500 bp sliding window coverage and chromosome summary
    //
    ch_mosdepth_input = ch_bam
        .join(ch_assembly, by: 0)
        .multiMap { meta, bam, bai, fasta ->
            bam:   tuple(meta, bam, bai, [])
            fasta: tuple(meta, fasta)
        }

    MOSDEPTH (
        ch_mosdepth_input.bam,
        ch_mosdepth_input.fasta,
        []
    )

    //
    // MODULE: BARRNAP — Predict ribosomal RNA genes across the assembly (eukaryota)
    //
    ch_barrnap_input = ch_assembly
        .map { meta, fasta -> tuple(meta, fasta, 'euk') }

    BARRNAP (
        ch_barrnap_input
    )

    //
    // MODULE: EXTRACTTELOMERICREADS — Dynamically extract telomeric reads from BAM
    //
    EXTRACTTELOMERICREADS (
        ch_bam,
        val_telomere_repeat
    )

    //
    // MODULE: SOFTCLIPENDS — Annotate softclipped alignments and overhangs at sequence ends
    //
    ch_softclipends_input = ch_assembly
        .combine(ch_bam, by: 0)
        .map { meta, assembly, bam, bai ->
            tuple(meta, assembly, bam, bai)
        }

    SOFTCLIPENDS (
        ch_softclipends_input,
        val_telomere_repeat
    )

    //
    // MODULE: TELOCLIP_EXTRACT — Dedicated teloclip filtering and soft-clipped overhang extraction
    //
    ch_teloclip_input = ch_bam
        .join(ch_assembly, by: 0)
        .map { meta, bam, bai, fasta ->
            tuple(meta, bam, bai, fasta)
        }

    TELOCLIP_EXTRACT (
        ch_teloclip_input,
        val_telomere_repeat
    )

    //
    // MODULE: TELOMERICJUNCTIONPROFILER — PDE-aware subtelomeric junction deconvolution
    //
    def policy_candidates = [
        params.curation_policy,
        "${projectDir}/assets/curation_policy.json",
        "${workflow.projectDir}/assets/curation_policy.json"
    ]
    def resolved_policy = policy_candidates.find { x -> x && file(x).exists() }
    if (!resolved_policy) {
        error("Could not find assets/curation_policy.json in any expected location (projectDir: ${projectDir}, workflow.projectDir: ${workflow.projectDir}, or params.curation_policy).")
    }
    ch_policy_file = file(resolved_policy, checkIfExists: true)
    ch_profiler_input = EXTRACTTELOMERICREADS.out.reads
        .join(ch_assembly, by: 0)
        .join(DELFIES.out.bed, by: 0)
        .map { meta, reads, fasta, delfies ->
            tuple(meta, reads, fasta, delfies, ch_policy_file)
        }

    TELOMERICJUNCTIONPROFILER (
        ch_profiler_input,
        val_telomere_repeat
    )

    //
    // MODULE: IDENTIFYPUTATIVEGRS — Classify regions into putative_core vs putative_GRS
    //
    ch_identify_grs_input = ch_assembly
        .join(DELFIES.out.foci_s2g, by: 0)
        .join(MOSDEPTH.out.regions_bed, by: 0)
        .join(RED.out.bed, by: 0)
        .multiMap { meta, assembly, foci, mosdepth, red_bed ->
            assembly: tuple(meta, assembly)
            foci:     tuple(meta, foci)
            mosdepth: tuple(meta, mosdepth)
            red:      tuple(meta, red_bed)
        }

    IDENTIFYPUTATIVEGRS (
        ch_identify_grs_input.assembly,
        ch_identify_grs_input.foci,
        ch_identify_grs_input.mosdepth,
        ch_identify_grs_input.red,
        val_chromosomes
    )

    //
    // MODULE: MOSDEPTHQUANTIZE — Quantize coverage at the inferred T_GRS (MAPQ 0), flag RED repeat overlaps
    //
    ch_quantize_input = ch_bam
        .join(RED.out.bed, by: 0)
        .join(IDENTIFYPUTATIVEGRS.out.core_coverage_tsv, by: 0)
        .multiMap { meta, bam, bai, red_bed, cov_tsv ->
            bam:      tuple(meta, bam, bai)
            red:      tuple(meta, red_bed)
            cov:      tuple(meta, cov_tsv)
        }

    MOSDEPTHQUANTIZE (
        ch_quantize_input.bam,
        ch_quantize_input.red,
        ch_quantize_input.cov
    )

    // MODULE: GFASTATSGAPS — assembly N-gap intervals, input to SEGMENTQUANTIZED
    GFASTATSGAPS (
        ch_assembly
    )

    // MODULE: SEGMENTQUANTIZED — final three-class call from quantized depth, anchored by DELFIES breakpoints
    ch_segment_input = IDENTIFYPUTATIVEGRS.out.summary
        .join(BARRNAP.out.gff, by: 0)
        .join(GFASTATSGAPS.out.gaps_bed, by: 0)
        .join(RED.out.bed, by: 0)
        .join(MOSDEPTH.out.regions_bed, by: 0)
        .join(IDENTIFYPUTATIVEGRS.out.breakpoints_tsv, by: 0)
        .multiMap { meta, summary, barrnap, gaps, red_bed, regions, breakpoints ->
            summary:     tuple(meta, summary)
            barrnap:     tuple(meta, barrnap)
            gaps:        tuple(meta, gaps)
            red:         tuple(meta, red_bed)
            regions:     tuple(meta, regions)
            breakpoints: tuple(meta, breakpoints)
        }

    SEGMENTQUANTIZED (
        ch_segment_input.summary,
        ch_segment_input.barrnap,
        ch_segment_input.gaps,
        ch_segment_input.red,
        ch_segment_input.regions,
        ch_segment_input.breakpoints,
        val_chromosomes
    )

    // MODULE: MOSDEPTHCLASS — per-region depth over the final classification segments (core / GRS / uncertain)
    ch_class_input = ch_bam
        .join(SEGMENTQUANTIZED.out.bed, by: 0)
        .multiMap { meta, bam, bai, segments_bed ->
            bam:      tuple(meta, bam, bai)
            segments: tuple(meta, segments_bed)
        }

    MOSDEPTHCLASS (
        ch_class_input.bam,
        ch_class_input.segments
    )

    emit:
    red_bed               = RED.out.bed
    delfies_bed           = DELFIES.out.bed
    delfies_foci_s2g      = DELFIES.out.foci_s2g
    grs_quantized_bed     = MOSDEPTHQUANTIZE.out.quantized_bed
    class_regions_bed     = MOSDEPTHCLASS.out.class_regions_bed
    class_regions_csi     = MOSDEPTHCLASS.out.class_regions_csi
    mosdepth_summary      = MOSDEPTH.out.summary_txt
    mosdepth_regions      = MOSDEPTH.out.regions_bed
    barrnap_gff           = BARRNAP.out.gff
    pde_segments_bed      = SEGMENTQUANTIZED.out.bed
    grs_summary_tsv       = SEGMENTQUANTIZED.out.summary
    fissions_tsv          = SEGMENTQUANTIZED.out.fissions
    telomeric_reads       = EXTRACTTELOMERICREADS.out.reads
    terminal_softclips    = SOFTCLIPENDS.out.softclips
    terminal_ends_summary = SOFTCLIPENDS.out.summary
    teloclip_overhangs    = TELOCLIP_EXTRACT.out.overhangs
    telo_junction_json    = TELOMERICJUNCTIONPROFILER.out.json
    telo_junction_tsv     = TELOMERICJUNCTIONPROFILER.out.tsv
}
