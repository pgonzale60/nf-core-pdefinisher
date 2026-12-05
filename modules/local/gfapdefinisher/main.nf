process GFAPDEFINISHER {
    tag "$meta.id"
    label 'process_low'

    // Packaged runtime: gfapdefinisher, Python 3.11, minimap2 2.30 and seqkit 2.10.0. See the
    // gfapdefinisher repository's docs/RELEASE.md for the source commit and build recipe.
    container 'ghcr.io/pgonzale60/gfapdefinisher@sha256:2cc7939772857e3c0fba4bcb42038714c9560ea48a7fab4e2689671787ffeda0'

    input:
    tuple val(meta), path(assembly), path(gfa), path(end_archive, stageAs: 'end_archive'),
        path(raw_gfa), path(tiara), path(barrnap), path(ont_paf), path(raw_ont_paf, stageAs: 'raw_ont_alignment.paf'),
        path(ont_reads), path(hifi_reads), path(recipe),
        path(hifi_patch_approvals), path(graph_approvals), path(bam_evidence), path(gap_patches, stageAs: 'hifi_gap_payloads'),
        path(walker_extensions, stageAs: 'walker_extensions'), path(rdna_cassettes, stageAs: 'rdna_cassettes')
    path handoff_script
    path package_script
    path edit_plan_script
    path hifi_patch_script
    path gap_edit_script
    path assessment_lib
    path auto_approve_script
    path read_fallback_script
    path duplication_audit_script
    path auto_approve_policy
    val executable
    val auto_approve

    // Discovery runs (no recipe, approvals or auto_approve) publish graph_evidence only, never an unedited "curated" assembly.
    output:
    tuple val(meta), path("${meta.id}.curated.fasta*"), optional: true, emit: curated_fasta
    tuple val(meta), path("${meta.id}.curated.agp"), optional: true, emit: curated_agp
    tuple val(meta), path("${meta.id}.components.fasta"), optional: true, emit: components_fasta
    tuple val(meta), path("${meta.id}.mitochondrial.fasta"), optional: true, emit: mitochondrial_fasta
    tuple val(meta), path('graph_evidence'), emit: evidence
    tuple val(meta), path("${meta.id}.final_assembly_assessment.json"), optional: true, emit: assessment

    script:
    def inputs = [raw_gfa: raw_gfa, tiara: tiara, barrnap: barrnap, ont_paf: ont_paf, raw_ont_paf: raw_ont_paf,
                  ont_reads: ont_reads, hifi_reads: hifi_reads, recipe: recipe,
                  hifi_patch_approvals: hifi_patch_approvals, graph_approvals: graph_approvals, gap_patches: gap_patches,
                  walker_extensions: walker_extensions, rdna_cassettes: rdna_cassettes]
        .findAll { _key, value -> value }
        .collect { key, value -> "--${key.replace('_', '-')} \"${value}\"" }
        .join(' ')
    def bam_args = bam_evidence ? '--bam-evidence ' + bam_evidence.collect { "\"${it}\"" }.join(' ') : ''
    def auto_args = auto_approve ? "--auto-approve --auto-approve-policy \"${auto_approve_policy}\"" : ''
    """
    PYTHONPATH="\$PWD" python3 "${handoff_script}" \\
        --curated "${assembly}" \\
        --gfa "${gfa}" \\
        --end-archive "${end_archive}" \\
        --chromosomes "${meta.chromosomes}" \\
        --telomere "${meta.telomere_repeat}" \\
        --gfapdefinisher "${executable}" \\
        --threads ${task.cpus} \\
        --audit-policy "${auto_approve_policy}" \\
        --outdir graph_evidence \\
        ${inputs} ${bam_args} ${auto_args}
    if [[ -d graph_evidence/assembly ]]; then
        if [[ -f graph_evidence/assembly/assembly.fasta ]]; then
            ln graph_evidence/assembly/assembly.fasta "${meta.id}.curated.fasta"
        else
            ln graph_evidence/assembly/assembly.fasta.gz "${meta.id}.curated.fasta.gz"
        fi
        ln graph_evidence/assembly/assembly.agp "${meta.id}.curated.agp"
        ln graph_evidence/assembly/components.fasta "${meta.id}.components.fasta"
        if [[ -f graph_evidence/assembly/mitochondrial.fasta ]]; then
            ln graph_evidence/assembly/mitochondrial.fasta "${meta.id}.mitochondrial.fasta"
        fi
        ln graph_evidence/evidence/final_assembly_assessment.json "${meta.id}.final_assembly_assessment.json"
    fi
    """

    stub:
    def fasta_suffix = recipe || !assembly.name.endsWith('.gz') ? '' : '.gz'
    def delivers = recipe || hifi_patch_approvals || graph_approvals || auto_approve
    """
    mkdir graph_evidence
    touch graph_evidence/inputs.json
    if ${delivers ? 'true' : 'false'}; then
        touch "${meta.id}.curated.fasta${fasta_suffix}" "${meta.id}.curated.agp" "${meta.id}.components.fasta"
        touch "${meta.id}.final_assembly_assessment.json"
    fi
    """
}
