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

## Records placed by read fills

An applied read fill that already carries at least `placed_record_fraction` (0.95) of an unplaced or unlocalised record, in blocks of at least `placed_record_identity` (95%), places that record: it is removed from the delivered FASTA, AGP and plan and listed under `placed_records` (record, length, coverage, fill id) in `read_fallbacks.json` and `assembly_plan.json`. Records are assigned longest first and only if they claim their own interval of the fill (at most `placed_record_overlap`, 10%, already claimed by longer placed records), so repeat copies that one fill copy covers are not all removed. rDNA cassette fills never place records, since a cassette is a representative unit array, not a locus. Chromosomes and mitochondrial records are never removed this way, and a partly contained record stays in the delivery, where the duplication audit reports the duplicated part.

## Gap edits

With `--auto_approve` and BAM evidence, `evidence/gap_edits.json` lists every `INVERT_AND_STITCH`, `CLOSE_GAP_COLINEAR`, `EXCISE_DUMMY_GAP` and `EXCISE_OVERLAP_ARTIFACT` card with `status` (`applied` or `withheld`), `reason`, its curated-reference interval and, when applied, the delivered `final_interval`, `removed_bp` and `inverted_bp`. Excise-overlap rows add `overlap_kmer_fraction`, the share of the cut 31-mers found in the flanks. Applied edits appear in `assembly_plan.json`: an inverted block is a `reference` part with `strand: "-"`, and an excision leaves two parts whose source coordinates are not contiguous, which the duplication audit treats as a join.

## Duplication audit

Every graph delivery is compared with its input assembly around its joins. Windows of `seam_window_bp` (20 kb by default) around every plan part boundary and every component junction of a finish scaffold, plus the whole span of every inserted read fill and HiFi patch (rDNA cassettes excluded), are cut into `tile_bp` tiles and mapped to the delivery and to the input. `evidence/duplication_audit.json` and `duplication_audit.tsv` list runs of at least `min_bp` (2 kb by default) whose copy number in the delivered nuclear sequence exceeds the copy number of the same sequence in the input, and that touch a join (within `seam_margin_bp`, 1 kb by default) or lie in an inserted part. Direct and inverted (foldback) copies are reported, on the same record or across records. Each copy carries its role (`introduced` for the copy the edit contributed, `retained_copy` for a flagged partner it duplicates), its alignment partners and the assembly-plan part (`<source>:<record>`) it was attributed to. `introduced_duplications` in `final_assembly_assessment.json` summarises the count, base pairs and per-edit totals, and `CURATIONSUMMARY` shows them in the per-genome matrix and TSV.

Repeats at equal copy number in the input, terminal telomere tracts, repeat families and satellites (positions with `repeat_family_copies` or more input or delivered copies) and rDNA cassette fills are not flagged. The audit is report-only: it never changes the delivered sequence. A gain inside one assembled piece, away from any join, is not audited, and a delivery without an assembly plan has no known joins, so nothing is audited. `audited_windows` and `audited_bp` in the JSON record the audited extent.

## Cohort summary and run provenance

`curation_summary/` contains Markdown, TSV and JSON summaries. The graph row uses the delivered assembly assessment. BAM-only measurements are unavailable in a graph-only row. The table identifies the delivery route for each sample.

`pipeline_info/` records run parameters, software versions and execution metadata. The BAM route also publishes MultiQC when run with its report inputs. Consult the run trace and validation outputs when interpreting a change to the assembly.
