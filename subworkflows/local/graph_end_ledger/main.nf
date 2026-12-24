//
// SUBWORKFLOW: GRAPH_END_LEDGER
// Builds the per-end evidence ledger (`<sample>.end_ledger.tsv`) for each graph-route sample:
//   1. HiFi and ONT reads aligned to the frozen assembly (primary alignments only)
//   2. Telomere-bearing HiFi and ONT reads for the tract scan (HiFi reuses GRAPH_PREREQUISITES' fishing)
//   3. Hifiasm primary unitigs aligned to the frozen assembly
//   4. ENDLEDGER ladder
// A sample with no read source (no hifi_reads, bam or ont_reads) has no ledger evidence and gets no ledger.
//

include { FISHTELOMERICREADS as FISHTELOMERICREADS_HIFI } from '../../../modules/local/fishtelomericreads/main'
include { FISHTELOMERICREADS as FISHTELOMERICREADS_ONT  } from '../../../modules/local/fishtelomericreads/main'
include { GFATOFASTA as GFATOFASTA_LEDGER               } from '../../../modules/local/gfatofasta/main'
include { MINIMAP2_ALIGN as MINIMAP2_LEDGER_HIFI        } from '../../../modules/local/minimap2/align/main'
include { MINIMAP2_ALIGN as MINIMAP2_LEDGER_ONT         } from '../../../modules/local/minimap2/align/main'
include { MINIMAP2_ALIGN as MINIMAP2_LEDGER_UNITIGS     } from '../../../modules/local/minimap2/align/main'
include { ENDLEDGER                                     } from '../../../modules/local/endledger/main'

def hasHifi(inputs, bam) { inputs.hifi_reads || bam }
def hasReads(inputs, bam) { hasHifi(inputs, bam) || inputs.ont_reads }
def keyed(ch) { ch.map { meta, value -> tuple(meta.id, value) } }

workflow GRAPH_END_LEDGER {

    take:
    ch_graph_samples     // channel: [ val(delivery_meta), path(assembly), path(gfa), val(inputs_map), path(bam_or_empty) ]
    hifi_fished          // channel: [ val(meta), path(reads) ] from GRAPH_PREREQUISITES (samples without a pre-supplied end_archive)
    prereq_unitigs       // channel: [ val(meta), path(unitigs) ] from GRAPH_PREREQUISITES (samples lacking tiara or barrnap)
    end_clusters_config  // path: telomeric_end_clusters.json
    policy               // path: end_ledger_policy.json
    telomere_repeat      // val: default telomere repeat

    main:

    def end_cfg = new groovy.json.JsonSlurper().parse(end_clusters_config)

    def ch_eligible = ch_graph_samples.filter { _meta, _asm, _gfa, inputs, bam -> hasReads(inputs, bam) }
    def ch_ids      = ch_eligible.map { meta, _asm, _gfa, _inputs, _bam -> meta.id }

    // -------------------------------------------------------------------------
    // HiFi: alignment to the frozen assembly and telomere-bearing reads
    // -------------------------------------------------------------------------
    def ch_hifi = ch_eligible
        .filter { _meta, _asm, _gfa, inputs, bam -> hasHifi(inputs, bam) }
        .map { meta, asm, _gfa, inputs, bam ->
            tuple(meta, inputs.hifi_reads ? file(inputs.hifi_reads, checkIfExists: true) : bam, asm)
        }

    MINIMAP2_LEDGER_HIFI(
        ch_hifi.map { meta, reads, _asm -> tuple(meta, reads) },
        ch_hifi.map { meta, _reads, asm -> tuple(meta, asm) },
        false, '', true, false, false
    )

    // GRAPH_PREREQUISITES fishes HiFi reads only where no end_archive was supplied.
    FISHTELOMERICREADS_HIFI(
        ch_graph_samples
            .filter { _meta, _asm, _gfa, inputs, bam -> inputs.end_archive && hasHifi(inputs, bam) }
            .map { meta, _asm, _gfa, inputs, bam ->
                tuple(meta, inputs.hifi_reads ? file(inputs.hifi_reads, checkIfExists: true) : bam, meta.telomere_repeat)
            },
        end_cfg.bbduk_seed_copies,
        end_cfg.bbduk_max_k,
        end_cfg.bbduk_hdist,
        end_cfg.bam_exclude_flags
    )
    def ch_hifi_fished = hifi_fished.mix(FISHTELOMERICREADS_HIFI.out.reads)

    // -------------------------------------------------------------------------
    // ONT: alignment to the frozen assembly and telomere-bearing reads
    // -------------------------------------------------------------------------
    def ch_ont = ch_eligible
        .filter { _meta, _asm, _gfa, inputs, _bam -> inputs.ont_reads }
        .map { meta, asm, _gfa, inputs, _bam -> tuple(meta, file(inputs.ont_reads, checkIfExists: true), asm) }

    MINIMAP2_LEDGER_ONT(
        ch_ont.map { meta, reads, _asm -> tuple(meta, reads) },
        ch_ont.map { meta, _reads, asm -> tuple(meta, asm) },
        false, '', true, false, false
    )

    FISHTELOMERICREADS_ONT(
        ch_ont.map { meta, reads, _asm -> tuple(meta, reads, meta.telomere_repeat) },
        end_cfg.bbduk_seed_copies,
        end_cfg.bbduk_max_k,
        end_cfg.bbduk_hdist,
        end_cfg.bam_exclude_flags
    )

    // -------------------------------------------------------------------------
    // Unitigs: reuse GRAPH_PREREQUISITES' FASTA, convert the GFA where it was skipped
    // -------------------------------------------------------------------------
    GFATOFASTA_LEDGER(
        ch_eligible
            .filter { _meta, _asm, _gfa, inputs, _bam -> inputs.tiara && inputs.barrnap }
            .map { meta, _asm, gfa, _inputs, _bam -> tuple(meta, gfa) }
    )
    def ch_unitigs = prereq_unitigs.mix(GFATOFASTA_LEDGER.out.fasta)
        .map { meta, fasta -> tuple(meta.id, fasta) }
        .join(ch_ids.map { id -> tuple(id) }, by: 0)

    def ch_unitig_job = ch_eligible
        .map { meta, asm, _gfa, _inputs, _bam -> tuple(meta.id, meta, asm) }
        .join(ch_unitigs, by: 0, failOnMismatch: true, failOnDuplicate: true)
    MINIMAP2_LEDGER_UNITIGS(
        ch_unitig_job.map { _id, meta, _asm, fasta -> tuple(meta, fasta) },
        ch_unitig_job.map { _id, meta, asm, _fasta -> tuple(meta, asm) },
        false, '', true, false, false
    )

    // -------------------------------------------------------------------------
    // ENDLEDGER: join per-sample inputs; [] where an input does not exist for the sample
    // -------------------------------------------------------------------------
    def ch_ledger_in = ch_eligible
        .map { meta, asm, _gfa, _inputs, _bam ->
            tuple(meta.id, meta, asm)
        }
        .join(keyed(ch_hifi_fished), by: 0, remainder: true)
        .join(keyed(FISHTELOMERICREADS_ONT.out.reads), by: 0, remainder: true)
        .join(keyed(MINIMAP2_LEDGER_HIFI.out.paf), by: 0, remainder: true)
        .join(keyed(MINIMAP2_LEDGER_ONT.out.paf), by: 0, remainder: true)
        .join(ch_unitigs, by: 0, remainder: true)
        .join(keyed(MINIMAP2_LEDGER_UNITIGS.out.paf), by: 0, remainder: true)
        .map { _id, meta, asm, hifi_reads, ont_reads, hifi_paf, ont_paf, unitigs, unitig_paf ->
            tuple(meta, asm, [hifi_reads, ont_reads].findAll { reads -> reads }, hifi_paf ?: [], ont_paf ?: [], unitigs ?: [], unitig_paf ?: [], [])
        }

    ENDLEDGER(ch_ledger_in, policy, telomere_repeat)

    emit:
    ledger = ENDLEDGER.out.ledger // [ val(meta), path(end_ledger.tsv) ]
}
