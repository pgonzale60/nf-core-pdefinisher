process ENDLEDGER {
    tag "$meta.id"
    label 'process_low'

    container 'community.wave.seqera.io/library/samtools_minimap2_vsearch_python:1aa370c14225a820'

    input:
    tuple val(meta), path(assembly), path(tract_reads), path(hifi_paf), path(ont_paf), path(unitigs), path(unitig_paf), path(port_evidence)
    path policy
    val telomere_repeat

    output:
    tuple val(meta), path("${prefix}.end_ledger.tsv"), emit: ledger
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // meta.chromosomes is the cohort run definition's chromosome set; empty means every assembly record.
    def chrom_arg    = meta['chromosomes'] ? "--chromosomes \"${meta['chromosomes']}\"" : ''
    def eff_telo     = meta.telomere_repeat ?: telomere_repeat
    def reads_args   = tract_reads ? tract_reads.collect { f -> "--reads \"${f}\"" }.join(' ') : ''
    def hifi_arg     = hifi_paf ? "--paf hifi=\"${hifi_paf}\"" : ''
    def ont_arg      = ont_paf ? "--paf ont=\"${ont_paf}\"" : ''
    def unitigs_arg  = unitigs && unitig_paf ? "--unitigs \"${unitigs}\" --unitig-paf \"${unitig_paf}\"" : ''
    def port_arg     = port_evidence ? "--port-evidence \"${port_evidence}\"" : ''
    """
    # Tool: pde_end_ledger.py | Script-SHA: a45a2b049ade6aae
    pde_end_ledger.py \\
        --sample "${prefix}" \\
        --assembly "${assembly}" \\
        ${chrom_arg} \\
        --telomere-repeat "${eff_telo}" \\
        --policy "${policy}" \\
        ${reads_args} \\
        ${hifi_arg} \\
        ${ont_arg} \\
        ${unitigs_arg} \\
        ${port_arg} \\
        --commands "${task.process}:pde_end_ledger.py" \\
        --out "${prefix}.end_ledger.tsv"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'sample\\tchrom\\tend\\tcall\\trdna_gap\\tterminal_structure\\tcap_reads\\ttract_repeats\\tflank_anchor\\tsomatic_cluster\\tgraph_support\\tmethod\\tcommands\\tstatus\\tnotes\\tpatch_source\\tcrossing_reads\\ttract_ended_reads\\texpected_support\\n' > ${prefix}.end_ledger.tsv
    """
}
