//
// SUBWORKFLOW: GRAPH_ONT_ALIGNMENT
// Aligns ONT reads to the primary and raw unitig graphs in dedicated multi-CPU tasks so that
// GFAPDEFINISHER only consumes PAFs. Pre-supplied samplesheet PAFs are reused as-is.
//

include { GFATOFASTA as GFATOFASTA_PRIMARY    } from '../../../modules/local/gfatofasta/main'
include { GFATOFASTA as GFATOFASTA_RAW        } from '../../../modules/local/gfatofasta/main'
include { MINIMAP2_ALIGN as MINIMAP2_ONT      } from '../../../modules/local/minimap2/align/main'
include { MINIMAP2_ALIGN as MINIMAP2_RAW_ONT  } from '../../../modules/local/minimap2/align/main'

// Pair each sample's reads with its own graph before splitting into the module's two inputs.
def alignmentInputs(ch_reads, ch_unitigs) {
    ch_reads
        .join(ch_unitigs.map { meta, fasta -> tuple(meta.id, fasta) }, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .multiMap { _id, meta, reads, fasta ->
            reads: tuple(meta, reads)
            reference: tuple(meta, fasta)
        }
}

workflow GRAPH_ONT_ALIGNMENT {

    take:
    ch_graph_samples // channel: [ val(delivery_meta), path(assembly), path(gfa), val(inputs_map), path(bam_or_empty) ]

    main:

    // -------------------------------------------------------------------------
    // ONT reads to the primary unitig graph
    // -------------------------------------------------------------------------
    def ch_primary_needed = ch_graph_samples.filter { _meta, _asm, _gfa, inputs, _bam -> inputs.ont_reads && !inputs.ont_paf }

    GFATOFASTA_PRIMARY(ch_primary_needed.map { meta, _asm, gfa, _inputs, _bam -> tuple(meta, gfa) })
    def primary = alignmentInputs(
        ch_primary_needed.map { meta, _asm, _gfa, inputs, _bam -> tuple(meta.id, meta, file(inputs.ont_reads, checkIfExists: true)) },
        GFATOFASTA_PRIMARY.out.fasta
    )
    MINIMAP2_ONT(primary.reads, primary.reference, false, '', true, false, false)

    def ch_ont_paf = ch_graph_samples
        .filter { _meta, _asm, _gfa, inputs, _bam -> !(inputs.ont_reads && !inputs.ont_paf) }
        .map { meta, _asm, _gfa, inputs, _bam -> tuple(meta.id, inputs.ont_paf ? file(inputs.ont_paf, checkIfExists: true) : []) }
        .mix(MINIMAP2_ONT.out.paf.map { meta, paf -> tuple(meta.id, paf) })

    // -------------------------------------------------------------------------
    // ONT reads to the raw unitig graph
    // -------------------------------------------------------------------------
    def ch_raw_needed = ch_graph_samples.filter { _meta, _asm, _gfa, inputs, _bam ->
        inputs.raw_gfa && inputs.ont_reads && !inputs.raw_ont_paf
    }

    GFATOFASTA_RAW(ch_raw_needed.map { meta, _asm, _gfa, inputs, _bam -> tuple(meta, file(inputs.raw_gfa, checkIfExists: true)) })
    def raw = alignmentInputs(
        ch_raw_needed.map { meta, _asm, _gfa, inputs, _bam -> tuple(meta.id, meta, file(inputs.ont_reads, checkIfExists: true)) },
        GFATOFASTA_RAW.out.fasta
    )
    MINIMAP2_RAW_ONT(raw.reads, raw.reference, false, '', true, false, false)

    def ch_raw_ont_paf = ch_graph_samples
        .filter { _meta, _asm, _gfa, inputs, _bam -> !(inputs.raw_gfa && inputs.ont_reads && !inputs.raw_ont_paf) }
        .map { meta, _asm, _gfa, inputs, _bam -> tuple(meta.id, inputs.raw_ont_paf ? file(inputs.raw_ont_paf, checkIfExists: true) : []) }
        .mix(MINIMAP2_RAW_ONT.out.paf.map { meta, paf -> tuple(meta.id, paf) })

    emit:
    pafs = ch_ont_paf.join(ch_raw_ont_paf, by: 0, failOnMismatch: true, failOnDuplicate: true) // [ val(sample_id), path(ont_paf) or [], path(raw_ont_paf) or [] ]
}
