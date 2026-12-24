# nf-core/pdefinisher outputs

The workflow publishes evidence under `--outdir`. It never writes a FASTA or AGP.

| Location         | Contents                                                                                                                                                                                                                 |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `end_ledger/`    | `<sample>.end_ledger.tsv`: one row per chromosome end with its call, the evidence behind it and the `patch_source` slice.                                                                                                |
| `bam_evidence/`  | `*.pde_segments.bed`, `*.final.grs_summary.tsv`, `*.fissions.tsv`, quantized and per-class coverage, DELFIES breakpoints, mosdepth summary, terminal soft-clip tables, teloclip overhangs and telomeric junction tables. |
| `pipeline_info/` | Run parameters, software versions and execution metadata.                                                                                                                                                                |

## Per-end ledger

`end_ledger/<sample>.end_ledger.tsv` has one row per end of each declared chromosome: `sample`, `chrom`, `end` (`5p` or `3p`), `call`, `rdna_gap`, `terminal_structure`, `cap_reads`, `tract_repeats`, `flank_anchor`, `somatic_cluster`, `graph_support`, `method`, `commands`, `status`, `notes`, `patch_source`, `crossing_reads`, `tract_ended_reads` and `expected_support`. `call` is `CAP` only when at least two molecules, each anchored at least 1 kb into the flank, end in a telomere tract of at least 30 repeats, reads do not continue past it, and the end is shown to be germline (molecules beyond a somatic telomere-addition cluster, or depth just inside the site well below the chromosome median). Telomere on the input tip is held to the same rule. A possible somatic break, a unitig alone or a single molecule gives at most `PROVISIONAL`. `patch_source` names the one read, unitig or frozen-assembly slice (`<kind>:<record>:<start>-<end>:<strand>`) a `CAP` would copy; `status` is always `proposed`.
