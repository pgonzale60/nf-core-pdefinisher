//
// SUBWORKFLOW: END_LEDGER
// Builds the per-end evidence ledger (`<sample>.end_ledger.tsv`) from an assembly and its HiFi BAM:
//   1. Unitigs assembled from the telomere-bearing HiFi reads (candidate sequence only; no graph links are used)
//   2. HiFi reads and unitigs aligned to the input assembly (primary alignments only)
//   3. ENDLEDGER ladder
//

include { HIFIASM                                  } from '../../../modules/local/hifiasm/main'
include { MINIMAP2_ALIGN as MINIMAP2_LEDGER_HIFI    } from '../../../modules/local/minimap2/align/main'
include { MINIMAP2_ALIGN as MINIMAP2_LEDGER_UNITIGS } from '../../../modules/local/minimap2/align/main'
include { ENDLEDGER                                } from '../../../modules/local/endledger/main'

def hasFastqRecords(fastq) {
    fastq.withInputStream { stream ->
        new java.util.zip.GZIPInputStream(stream).withReader { reader ->
            reader.readLine()?.startsWith('@') ?: false
        }
    }
}

def primaryUnitigs(files) {
    (files instanceof List ? files : [files]).find { path -> path.name.endsWith('.p_utg.fa') }
}

def keyed(ch) { ch.map { meta, value -> tuple(meta.id, value) } }

workflow END_LEDGER {

    take:
    ch_assembly         // channel: [ val(meta), path(assembly) ]
    ch_bam              // channel: [ val(meta), path(bam), path(bai) ]
    ch_telomeric_reads  // channel: [ val(meta), path(fastq.gz) ] telomere-bearing reads of the same BAM
    policy              // path: end_ledger_policy.json
    telomere_repeat     // val: default telomere repeat

    main:

    HIFIASM(
        ch_telomeric_reads
            .filter { _meta, fastq -> workflow.stubRun || hasFastqRecords(fastq) }
            .map { meta, fastq -> tuple(meta, [fastq], []) },
        [[:], []],
        [[:], [], []],
        [[:], []],
        [[:], []]
    )
    // Few or short telomeric reads may assemble into nothing; the sample still gets a ledger from its reads.
    def ch_unitigs = HIFIASM.out.assembly_fasta
        .map { meta, files -> tuple(meta, primaryUnitigs(files)) }
        .filter { _meta, fasta -> fasta && (fasta.size() > 0 || workflow.stubRun) }

    def ch_hifi = ch_bam
        .map { meta, bam, _bai -> tuple(meta, bam) }
        .join(ch_assembly, by: 0, failOnMismatch: true, failOnDuplicate: true)
        .multiMap { meta, bam, assembly ->
            reads: tuple(meta, bam)
            reference: tuple(meta, assembly)
        }
    MINIMAP2_LEDGER_HIFI(ch_hifi.reads, ch_hifi.reference, false, '', true, false, false)

    def ch_unitig_job = ch_unitigs
        .join(ch_assembly, by: 0)
        .multiMap { meta, unitigs, assembly ->
            reads: tuple(meta, unitigs)
            reference: tuple(meta, assembly)
        }
    MINIMAP2_LEDGER_UNITIGS(ch_unitig_job.reads, ch_unitig_job.reference, false, '', true, false, false)

    def ch_ledger_in = ch_assembly
        .map { meta, assembly -> tuple(meta.id, meta, assembly) }
        .join(keyed(ch_telomeric_reads), by: 0, failOnMismatch: true, failOnDuplicate: true)
        .join(keyed(MINIMAP2_LEDGER_HIFI.out.paf), by: 0, failOnMismatch: true, failOnDuplicate: true)
        .join(keyed(ch_unitigs), by: 0, remainder: true)
        .join(keyed(MINIMAP2_LEDGER_UNITIGS.out.paf), by: 0, remainder: true)
        .map { _id, meta, assembly, reads, hifi_paf, unitigs, unitig_paf ->
            tuple(meta, assembly, reads, hifi_paf, unitigs ?: [], unitig_paf ?: [])
        }

    ENDLEDGER(ch_ledger_in, policy, telomere_repeat)

    emit:
    ledger = ENDLEDGER.out.ledger // [ val(meta), path(end_ledger.tsv) ]
}
