# nf-core/pdefinisher outputs

The workflow publishes results under `--outdir`. Each sample is delivered through either the BAM curation route or the graph-assisted route. A graph sample can also use a HiFi BAM to propose and apply approved gap patches. The cohort summary counts each delivered sample once.

## Assembly and evidence files

| Location                                             | Contents                                                                                                                                                                                                                             |
| ---------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `curated_assembly/`                                  | Delivered assembly FASTA, corresponding AGP, and component FASTA. Reconstruct the sequence by applying the AGP to its components. BAM-route deliveries also publish the curation audit and segregated sequence FASTAs where present. |
| `mitochondrial_assembly/`                            | Separate mitochondrial FASTA when a mitochondrial record is identified.                                                                                                                                                              |
| `curated_assembly/<sample>/graph_evidence/assembly/` | Packaged graph-assisted delivery, sequence gap inventory, unresolved join table, and source component coordinates when a reviewed recipe supplied them.                                                                              |
| `curated_assembly/<sample>/graph_evidence/graph/`    | Graph candidate evidence, including alternative distal placements and the molecules associated with each proposed join when the graph runtime supports typed evidence.                                                               |
| `curated_assembly/<sample>/graph_evidence/evidence/` | Phased family placements, curated end review, edit decisions, approved HiFi patch audit, and the final assembly assessment.                                                                                                          |
| `curation_synthesis/`                                | Proposed curation actions and their evidence.                                                                                                                                                                                        |
| `curation_evaluation/`                               | BAM-route per-sample scorecard and curation report.                                                                                                                                                                                  |
| `curation_validation/`                               | BAM realignment and validation outputs when validation is enabled and applicable.                                                                                                                                                    |

An approved graph edit records its chosen path, inward anchor and supporting molecules in the edit plan. A shared telomere family can support multiple candidate placements. The candidate records distinguish family or one-sided alignment support from molecules spanning a particular join.

## End caps, gaps and finished assemblies

The final assessment separates germline caps, somatic boundaries and unresolved ends. The nuclear end denominator uses the declared chromosome records. Mitochondrial and unplaced records are reported separately from those chromosome ends.

Supported rDNA placeholders retain credit for the flanking connection. The sequence and copy order within the array remain unresolved. A shared tandem repeat can leave the distal chromosome assignment unresolved, even if an observed sequence reaches a telomere elsewhere. Review the typed gap and end evidence before treating a proposed placement as an accepted join.

The **finished germline T2T** field requires assigned germline caps at every declared end and no unsupported nuclear gaps. The supported rDNA placeholders are excluded from that gap criterion. Cap completeness is reported separately.

## Duplication audit

Every graph delivery is compared with its input assembly. `evidence/duplication_audit.json` and `duplication_audit.tsv` list runs of at least `min_bp` (2 kb by default) whose copy number in the delivered nuclear sequence exceeds the copy number of the same sequence in the input. Direct and inverted (foldback) copies are reported, on the same record or across records. Each copy carries its role (`introduced` for the copy the edit contributed, `retained_copy` for the partner it duplicates), its alignment partners and the assembly-plan part (`<source>:<record>`) it was attributed to. `introduced_duplications` in `final_assembly_assessment.json` summarises the count, base pairs and per-edit totals, and `CURATIONSUMMARY` shows them in the per-genome matrix and TSV.

Repeats at equal copy number in the input, input families at or above `repeat_family_copies`, terminal telomere tracts, tandem arrays (at least `repeat_family_copies` delivered copies, mostly direct hits within `tandem_span_bp`) and rDNA cassette fills are not flagged. The audit is report-only: it never changes the delivered sequence. Each gain carries a `class`: `edit_seam` when either copy spans or abuts (within `seam_margin_bp`, 1 kb by default) a join (plan part boundary, read fill, HiFi patch or closure slice boundary, or a component junction of a finish scaffold) and `assembler_supported` when both copies lie inside one assembled piece, which usually means the input had collapsed a repeat the graph supports. `introduced_duplications` counts edit seams only; `introduced_duplications.assembler_supported` counts the rest, and both stay listed in the audit. Attribution needs the assembly plan (without one every gain is an edit seam); without one the flagged copy is labelled `unattributed`.

## Cohort summary and run provenance

`curation_summary/` contains Markdown, TSV and JSON summaries. The graph row uses the delivered assembly assessment. BAM-only measurements are unavailable in a graph-only row. The table identifies the delivery route for each sample.

`pipeline_info/` records run parameters, software versions and execution metadata. The BAM route also publishes MultiQC when run with its report inputs. Consult the run trace and validation outputs when interpreting a change to the assembly.
