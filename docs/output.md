# nf-core/pdefinisher outputs

The workflow publishes results under `--outdir`. A sample with a graph (`gfa`) is delivered by the graph-assisted route, the only route that publishes a curated FASTA. A sample with a BAM publishes reconnaissance evidence under `bam_evidence/` and never a FASTA or AGP.

## Assembly and evidence files

| Location                                             | Contents                                                                                                                                                                                                                                                                                           |
| ---------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `curated_assembly/`                                  | Delivered assembly FASTA, corresponding AGP, and component FASTA. Reconstruct the sequence by applying the AGP to its components.                                                                                                                                                                  |
| `mitochondrial_assembly/`                            | Separate mitochondrial FASTA when a mitochondrial record is identified.                                                                                                                                                                                                                            |
| `curated_assembly/<sample>/graph_evidence/assembly/` | Packaged graph-assisted delivery, sequence gap inventory, unresolved join table, and source component coordinates when a reviewed recipe supplied them.                                                                                                                                            |
| `curated_assembly/<sample>/graph_evidence/graph/`    | Graph candidate evidence, including alternative distal placements and the molecules associated with each proposed join when the graph runtime supports typed evidence.                                                                                                                             |
| `curated_assembly/<sample>/graph_evidence/evidence/` | Phased family placements, curated end review, edit decisions, `recipe_proposals.json` and `auto_approval_decisions.tsv` under `--auto_approve`, and the final assembly assessment.                                                                                                                 |
| `end_ledger/`                                        | `<sample>.end_ledger.tsv`: one row per chromosome end with the ladder call (`CAP`, `PROVISIONAL`, `OPEN`, `SATELLITE_PORT`), tract and read counts, the verbatim `patch_source` slice and `status` `proposed`. Published for every graph row with a read source, with or without `--auto_approve`. |
| `bam_evidence/`                                      | BAM-route evidence: `*.pde_segments.bed`, `*.final.grs_summary.tsv`, `*.fissions.tsv`, quantized and per-class coverage, DELFIES breakpoints, mosdepth summary, terminal soft-clip tables, teloclip overhangs and telomeric junction tables.                                                       |

An approved graph edit records its chosen path, inward anchor and supporting molecules in the edit plan. A shared telomere family can support multiple candidate placements. The candidate records distinguish family or one-sided alignment support from molecules spanning a particular join.

## End caps, gaps and finished assemblies

The final assessment separates germline caps, somatic boundaries and unresolved ends. The nuclear end denominator uses the declared chromosome records. Mitochondrial and unplaced records are reported separately from those chromosome ends.

Supported rDNA placeholders retain credit for the flanking connection. The sequence and copy order within the array remain unresolved. A shared tandem repeat can leave the distal chromosome assignment unresolved, even if an observed sequence reaches a telomere elsewhere. Review the typed gap and end evidence before treating a proposed placement as an accepted join.

The **finished germline T2T** field requires assigned germline caps at every declared end and no unsupported nuclear gaps. The supported rDNA placeholders are excluded from that gap criterion. Cap completeness is reported separately.

## Per-end ledger and automatic end edits

`end_ledger/<sample>.end_ledger.tsv` has one row per end of each declared chromosome: `sample`, `chrom`, `end` (`5p` or `3p`), `call`, `rdna_gap`, `terminal_structure`, `cap_reads`, `tract_repeats`, `flank_anchor`, `somatic_cluster`, `graph_support`, `method`, `commands`, `status`, `notes`, `patch_source`, `crossing_reads`, `tract_ended_reads` and `expected_support`. `call` is `CAP` only when at least two molecules, each anchored at least 1 kb into the flank, end in a telomere tract of at least 30 repeats, reads do not continue past it, and the end is shown to be germline (molecules beyond a somatic telomere-addition cluster, or depth just inside the site well below the chromosome median). Telomere on the input tip is held to the same rule. A possible somatic break, a unitig alone or a single molecule gives at most `PROVISIONAL`. `patch_source` names the one read, unitig or frozen-assembly slice (`<kind>:<record>:<start>-<end>:<strand>`) a `CAP` would copy; `status` is always `proposed`.

With `--auto_approve`, only `CAP` rows whose `patch_source` is a read or unitig are applied, and only the slice bytes beyond the chromosome tip are added. `evidence/recipe_proposals.json` lists every other end for owner review, and `evidence/end_ledger.tsv` is the ledger the run used. The delivery is checked base by base: every delivered base equals a recorded source slice or sits in a declared N gap, or the task fails. Internal gaps are never edited automatically.

## Cohort summary and run provenance

`curation_summary/` contains Markdown, TSV and JSON summaries. It covers graph-route deliveries and uses each delivered assembly assessment; samples without a delivery and BAM-route samples are not in the summary.

`pipeline_info/` records run parameters, software versions and execution metadata. Consult the run trace when interpreting a change to the assembly.
