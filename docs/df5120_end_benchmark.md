# DF5120 chromosome-end benchmark

This benchmark asks what a graph or a targeted read bridge adds to the Hifiasm primary contigs at the 12 named curated chromosome ends. It also audits the separately approved replay. Nuclear end results use the same chromosome orientation and marker panel across every arm.

## Inputs

Use the DF5120 files from a single archived Hifiasm build and a compatible pdefinisher run. Keep original molecule names. Store the input JSON alongside the run outputs.

| Input JSON key                                                                               | Value                                                                                                   |
| -------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `files.reference`                                                                            | Curated reference FASTA with records I, II, III, IV, V and X                                            |
| `files.hifiasm`                                                                              | Matching Hifiasm primary-contig FASTA                                                                   |
| `files.primary` and `files.raw`                                                              | Primary and raw unitig GFAs from that Hifiasm build                                                     |
| `files.ont_subset`                                                                           | FASTA or bgzipped FASTA of unique original ONT molecules                                                |
| `files.tiara`, `files.barrnap` and `files.phased_ends`                                       | Tiara, rDNA and phased telomere-family evidence compatible with the primary GFA                         |
| `files.reviewed_replay`, `files.replay_plan`, `files.replay_gaps` and `files.replay_patches` | Approved replay FASTA, assembly plan, typed gap table and HiFi patch ledger                             |
| `archived_wall_seconds`                                                                      | Verified archive runtimes by arm under `hifiasm` and `reviewed_replay`                                  |
| `threads`                                                                                    | Thread count for minimap2                                                                               |
| `ont_independent_of_hifiasm`                                                                 | Boolean. Use `true` only with documented proof that this ONT pool was excluded from graph construction. |

Add original-read files, Hifiasm logs, tool revisions and software image paths to the manifest. The runner records SHA-256 checksums for each path under `files`. Use the verified `gfapdefinisher` and minimap2 environment on the compute worker. The Farm22 comparison uses the same `gfapdefinisher` revision and software image as the archived pdefinisher replay.

## Run

```sh
python3 scripts/df5120_end_benchmark.py \
  --inputs inputs.json \
  --panel assets/benchmarks/df5120_end_loci.json \
  --output comparison
```

## Interpret the outputs

- `loci.tsv` projects fixed inward and distal markers into each assembly. A candidate closure requires unique, same-contig anchors in the expected order, an oriented terminal tract and no intervening sequence gaps. The raw unitig graph is used in the targeted read screen. The pinned `finish` revision uses the primary unitig graph to construct scaffolds.
- `read_bridges.tsv` records single molecules with two collinear alignments that cover separate flanking spans. Molecules from the discovery partition enter the ONT-assisted `finish` run. Molecules in the other partition are held out from that run. An observed bridge can nominate an edit even when automatic scaffolding abstains. The benchmark leaves approval and application of such proposals to the curation workflow.
- `summary.tsv` reports assembly outcomes and independently validated closures separately. An empty count of confirmed wrong joins shows how many were demonstrated. The candidate correctness counts indicate how much remains unknown.
- `replay_splices.tsv` checks that the original source read aligns across each reviewed ONT splice and both flanks. This tests linkage and replay. The sequence accuracy of an unpolished read insertion requires separate validation. The benchmark also checks the accepted HiFi patch digest at its final coordinates.
- `manifest.json` records input and output digests, invoked commands and measured wall times. Graph-arm wall times cover `finish`. The ONT alignment costs are recorded as separate steps. The archived replay and Hifiasm timings describe their original executions.

The archived DF5120 comparison is retrospective. Hifiasm used `--ul`, so the ONT molecule split tests the additional proposal stage. Independence from graph construction is unestablished. The curated marker panel includes a shared satellite control at III 5′ and a known rDNA linkage control at II 3′. Only explicitly typed rDNA array gaps qualify for the linkage control when gaps intervene between its anchors.
