# nf-core/pdefinisher outputs

The workflow publishes evidence under `--outdir`. It never writes a FASTA or AGP.

| Location         | Contents                                                                                                                                                                                                                 |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `end_ledger/`    | `<sample>.end_ledger.tsv`: one row per chromosome end with its call, the evidence behind it and the `patch_source` slice.                                                                                                |
| `bam_evidence/`  | `*.pde_segments.bed`, `*.final.grs_summary.tsv`, `*.fissions.tsv`, quantized and per-class coverage, DELFIES breakpoints, mosdepth summary, terminal soft-clip tables, teloclip overhangs and telomeric junction tables. |
| `pipeline_info/` | Run parameters, software versions and execution metadata.                                                                                                                                                                |

## Per-end ledger

`end_ledger/<sample>.end_ledger.tsv` has one row per end (`5p` or `3p`) of each declared chromosome. Three questions are answered separately, because each can be settled without the others:

| Column          | Values                                                 | Question                                                                                                                                                                                                                                                                                                                        |
| --------------- | ------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `telomere`      | `supported`, `unsupported`, `absent`                   | Do at least two uniquely anchored reads end in telomere at the outermost site? Telomere on the input tip needs the same support.                                                                                                                                                                                                |
| `germline_end`  | `supported`, `depth_only`, `contradicted`, `undecided` | Does the germline chromosome end there? `supported`: a minority of reads runs through the nearest somatic break and on to this telomere. `depth_only`: low read depth is the only evidence, and a second break inside eliminated DNA looks the same. `contradicted`: reads continue past the site, so the end lies further out. |
| `arm_link`      | `linked`, `blocked`, `conflicting`, `too_few`          | Do reads with unique sequence on both sides connect the tip to the core of this chromosome? `blocked` means a repeat longer than the reads.                                                                                                                                                                                     |
| `resolves_with` | list                                                   | Data that would settle what is still open: `longer_reads`, `more_coverage`, `germline_enriched_reads`, `hi_c`.                                                                                                                                                                                                                  |

Reads that continue past a site are sorted before they count against it:

- **Fold-back reads** (no telomere, clip realigning to the same place on the opposite strand) that are symmetric about their turn are library artefacts and are not counted: `foldback_reads_not_continuing`. Asymmetric ones still count.
- **Reads of another end** (a longer, uniquely anchored alignment reaching another chromosome end, with the segment here on its outward side; or shared outer sequence, below) are not counted: `reads_of_other_end`.
- **Outer telomere**: if the input tip ends in telomere and at least two of the remaining reads reach a second telomere at one site further out, the row describes that site (`outermost_site`, `patch_source`), and `notes` says `input_telomere_is_break` with the distance in `beyond_input_telomere`.
- **Shared outer sequence**: when two ends reach outer telomeres through the same sequence, it belongs to the end whose reads run into it from its input telomere. If that does not single one out, neither end is moved and `notes` says `owner_unknown`.
- All other continuing reads still give `contradicted`; `continuing_reads_at` and `continuing_reads_also_at` in `notes` show where they align.

An end is settled only when the first three are `supported`, `supported` and `linked`. Any other value means the reads do not show it, not that it is false; only `contradicted` and `conflicting` rest on evidence against. `patch_source` names the one read, unitig or input slice that carries the telomere, as `<read|unitig|frozen>:<record_id>:<start>-<end>:<+|->`. The remaining columns give the evidence and `notes` the reasons.
