# nf-core/pdefinisher

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.5.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.5.2)

## Introduction

**nf-core/pdefinisher** is a bioinformatics pipeline for **automated T2T finishing, gap resolution, and programmed DNA elimination (PDE) analysis** in species undergoing chromatin diminution.

In species with PDE, mixed germline and somatic sequencing libraries complicate assembly at elimination boundaries, internal satellite gaps and chromosome ends. `nf-core/pdefinisher` evaluates an existing assembly, applies supported edits and records the evidence for unresolved regions. It delivers a nuclear FASTA with a reconstructable AGP and component FASTA.

### Pipeline architecture

The graph-assisted route projects phased telomere families onto the whole-genome GFA and curated FASTA. `gfapdefinisher` reports competing paths and the molecules supporting each candidate. Reviewed graph edits and approved HiFi gap patches contribute to the final assembly. The BAM route uses the following stages.

1. **`PDE_RECONNAISSANCE`** — Parallel evidence collection on the input assembly:
   - Long-read alignment (`minimap2`), read-depth profiling (`mosdepth`), structural variant calling (`Sniffles2`), neo-telomere breakpoint detection (`DELFIES`), ribosomal DNA profiling (`barrnap`), tandem repeat masking (`RED`), and unplaced-to-chromosome whole-genome alignment.
   - Putative Germline-Restricted Sequence (`IDENTIFYPUTATIVEGRS`) classification from multi-modal coverage, telomere, and somatic/germline read signatures.
2. **`CURATIONSYNTHESIS`** — Automated synthesis of evidence into an explicit curation plan (`curation_plan.json`) identifying scaffold gaps, uncapped chromosome terminals, rDNA array fractures, and trans-chromosomal germline links.
3. **`CURATION_RESOLUTION`** — Targeted curation proposals:
   - `TARGETEDGAPASSEMBLY`: Local `hifiasm` assembly and graph bridging across internal scaffold gaps.
   - `TELOMEREWALKER`: Proposes extensions from local read evidence for review under the curation policy.
   - `RDNACASSETTERESOLVER` and `TRANSCHROMOSOMALLINKRESOLVER`: Evaluate rDNA flanking connections and germline-bridged chromosome ends.
4. **`ASSEMBLY_SURGERY`** — Deterministic AGP and FASTA reconstruction (`CURATIONAGPGENERATOR`) governed by declarative policy thresholds (`assets/curation_policy.json`).
5. **`CURATION_EVALUATION` & `CURATION_VALIDATION`** — Post-surgery audit of gap closures, telomere extensions, read-support verification, and multi-evidence somatic/germline architecture classification (`CURATIONSUMMARY`).
6. **`PDE_CURATED_VALIDATION`** — Independent re-alignment (`minimap2`), coverage (`mosdepth`), neo-telomere (`DELFIES`), and GRS validation on the final curated assembly.

## Usage

### Samplesheet Input

Provide one row per sample in a CSV or TSV. For BAM-based curation, supply the assembly and reads aligned to that exact assembly:

```csv
sample,assembly,bam,bai,chromosomes,assembly_name
oscheius_onirici,/path/to/curated.fa.gz,/path/to/hifi.bam,/path/to/hifi.bam.bai,I;II;III;IV;V;X,nxOscOnir1.1
```

For graph-based curation, supply the whole-genome primary Hifiasm GFA, phased telomere-family archive, and nuclear chromosome names:

```csv
sample,assembly,gfa,end_archive,chromosomes
DF5120,/path/to/curated.fa.gz,/path/to/asm.p_utg.gfa.gz,/path/to/end_clusters,I;II;III;IV;V;X
```

### Running the Pipeline

```bash
nextflow run pgonzale60/nf-core-pdefinisher \
   -profile singularity \
   --input samplesheet.csv \
   --telomere_repeat 'TTAGGC' \
   --outdir ./results
```

Optional parameters:

- `--telomere_repeat`: Canonical telomeric monomer repeat (default: `'TTAGGC'`).
- `--chromosomes`: Optional comma-separated list of primary chromosomes to restrict curation to (default: auto-detected from the assembly).
- `--curation_policy`: Path to custom JSON curation policy (default: `assets/curation_policy.json`).

See [release validation](docs/release_validation.md) for a small installation test, the DF5120 benchmark inputs and expected outputs, and delivery verification commands.

## Recon + motif only

To run mosdepth coverage, DELFIES S2G, GRS segment definition and CBM motif discovery without assembly surgery, rDNA assembly, read fishing or softclip analysis:

```bash
nextflow run recon_motif.nf --input samplesheet.csv --outdir results
```

## Package a reviewed assembly

Run `python3 scripts/package_reviewed_assembly.py --help` to package an accepted
FASTA without editing it. The package contains the original FASTA, AGP, component
FASTA, an end inventory, unresolved join coordinates, and checksums. The script
verifies that the AGP and components reconstruct the input sequence. Components
are slices of the reviewed FASTA. An optional reviewed recipe can preserve source
graph and read evidence if its expected FASTA checksum matches.

## Graph-based curation

The main workflow runs `gfapdefinisher` for rows with `gfa` and `end_archive`. Run it with an environment that provides Python 3, `gfapdefinisher`, minimap2, and seqkit. Set `--gfapdefinisher` to select a specific installed executable. The archive is the output directory of the telomeric read clustering workflow. Optional samplesheet columns are `raw_gfa`, `tiara`, `barrnap`, `ont_reads`, `ont_paf`, `raw_ont_paf`, `hifi_reads`, and `graph_recipe`. The `ont_paf` alignments must use the primary unitig graph as the reference. Supply `raw_ont_paf` to reuse alignments to `raw_gfa`. When `ont_reads` are supplied without these PAFs, the workflow aligns them to the primary and raw unitig graphs in dedicated 16-CPU `MINIMAP2_ONT` and `MINIMAP2_RAW_ONT` tasks. `gfapdefinisher` itself never aligns reads; it uses `ont_reads` and `hifi_reads` only to look up read sequence. A reviewed recipe can draw sequence from the raw GFA, the curated FASTA, and original HiFi or ONT reads.

`gfapdefinisher` proposes paths from the graph. The workflow projects telomere-family consensuses onto both graphs and the curated assembly, records competing placements, and retains local haplotype patterns and original molecule IDs. It passes the [phased-end evidence bundle](docs/phased_end_evidence.md) to executables that support `--end-evidence`. With a compatible executable and `raw_gfa`, it also searches the raw graph, using the ONT alignments to the raw graph when available. The resulting `graph/end_candidates.json` separates phased families, one-sided anchors and molecules that span the proposed junction. It retains competing placements and rDNA linkage evidence.

Without `graph_recipe`, approvals or `--auto_approve`, the run is in discovery mode: it publishes only `curated_assembly/<sample>/graph_evidence/` (proposals, `curation_edit_plan.json` and `curated_end_review.tsv` against the input ends). It publishes no curated FASTA, AGP, component FASTA or final assessment, and the sample is absent from the cohort curation summary. Supply `hifi_patch_approvals` alone to deliver the input assembly with the approved HiFi gap patches. With a recipe alone, it verifies and replays the reviewed nuclear assembly and retains curated records outside the recipe, such as the mitochondrial scaffold. With a recipe and `graph_approvals`, it retains the curated assembly and applies only the approved terminal slices. The workflow round-trips the delivery FASTA against its component AGP. BAM-based surgery runs for rows with BAM input alone.

Every graph delivery is also audited for sequence that its edits duplicated: `evidence/duplication_audit.json`/`.tsv`, `introduced_duplications` in `final_assembly_assessment.json` and a `CURATIONSUMMARY` column report copy-number gains of at least 2 kb (direct or inverted, same record or across records) against the input assembly, attributed to the edit that supplied them. Only sequence within `seam_window_bp` of a join (plan part boundary, read fill, HiFi patch, closure slice or finish-scaffold component junction) or inside an inserted part (whole span) is audited, so a gain inside one assembled piece away from joins is not reported. The audit is report-only; thresholds live under `duplication_audit` in `assets/auto_approve_policy.json`.

The workflow publishes identified mitochondrial records such as `scaffold_MT` to `mitochondrial_assembly/<sample>.mitochondrial.fasta`. The nuclear FASTA, AGP and component FASTA are published together in `curated_assembly/`.

To collect both sources of proposals for the same sample, supply `assembly_name` and a BAM aligned to the input curated FASTA on the graph row. The BAM resolvers run before surgery and contribute their blueprint and manifests to `curation_edit_plan.json`. The plan records curated-reference coordinates, competing graph placements, and the decision for each proposal. Optional motif discovery uses the same input FASTA and BAM coordinates.

### Approve graph closures per chromosome end

With a `graph_recipe`, set `graph_approvals` to approve individual chromosome-end closures. Use `evidence/graph_end_proposals.tsv` for the reference placement and `graph/end_candidates.json` for the spanning molecules. Each approval names the graph `end_id`, curated `record`, `side` and alignment `strand`, chosen `port`, supporting `molecule_ids`, and inward anchor. The anchor has a length `bp` of at least 30 bases and a SHA-256 of its sequence oriented from the end inward. Use optional `inward_anchor.start` for the anchor's zero-based start on the forward curated sequence when the approved splice replaces existing terminal bases. By default it uses the outermost `bp` bases. The approval file is bound to the curated reference, primary GFA and reviewed recipe by their SHA-256 digests.

```json
{
  "version": 1,
  "reference_sha256": "<curated reference SHA-256>",
  "graph_sha256": "<primary GFA SHA-256>",
  "recipe_sha256": "<recipe SHA-256>",
  "closures": [
    {
      "end_id": "S:5p",
      "record": "I",
      "side": "5p",
      "strand": "+",
      "port": "u+",
      "molecule_ids": ["read1"],
      "inward_anchor": { "bp": 100, "sha256": "<SHA-256 of the oriented anchor>" }
    }
  ]
}
```

An approval of a join requires typed spanning evidence. At least one of the listed molecules must distinguish the chosen port from its competitors. A `resolved` end in `end_catalog.tsv` needs no join: its finish path already reaches the telomeric unitig, so its approval needs no `molecule_ids` when the chosen port is that end's `horizon_port`. The chosen port must match the outward-facing source of the reviewed end, and the anchor must occur once in both the curated and reviewed chromosome. The workflow copies only the sequence outside the validated anchor from the recipe. It preserves the rest of the curated assembly and flags withheld and unapproved ends in `curation_edit_plan.json` and `curated_end_review.tsv`. An empty `closures` list keeps all curated ends. Independently approved HiFi patches still apply to compatible gaps outside the replaced reference intervals.

### Approve HiFi gap patches

Review `evidence/hifi_gap_patches.json` and the sequence payloads in `evidence/hifi_patch_sequences.fasta`. On the next run, set the samplesheet column `hifi_patch_approvals` to a JSON file containing the curated reference checksum and the IDs and sequence checksums you approve. Copy these values from the gap-patch report. Run with `-resume` to reuse the BAM resolver tasks.

```json
{
  "version": 1,
  "reference_sha256": "<curated reference file SHA-256>",
  "patches": [{ "gap_id": "CARD-02", "patch_sha256": "<approved patch sequence SHA-256>" }]
}
```

The workflow applies approved patches after any reviewed graph replay. A patch must target an internal N-gap in the curated reference. At least one resolver-reported flank must uniquely anchor the locus in each assembly, and both flanks must delimit an intact gap in the accepted assembly in the expected order and orientation. The workflow records patches that are already present or withheld, including attempts to replace accepted graph sequence, anchored rDNA placeholders, or unresolved satellite ports. The final FASTA and AGP include the applied patches, and the assembly plan records their source and final coordinates.

The graph evidence bundle includes `curated_end_review.tsv`, `graph_end_proposals.tsv`, and `family_placements.tsv`. `sequence_gaps.tsv` records both linkage and missing sequence. For an anchored rDNA array the flanking connection is supported, while the sequence and copy order within the array remain unresolved. `unresolved_joins.tsv` records gaps with unresolved or unassessed linkage, including tandem repeats with competing distal placements.

### Deliver in one pass with `--auto_approve`

With `--auto_approve`, a graph row delivers in a single run. The workflow drafts any recipe or approval the samplesheet does not supply; supplied `graph_recipe`, `graph_approvals` and `hifi_patch_approvals` always take precedence. Without a `graph_recipe`, it assigns each nuclear chromosome the one `finish` scaffold that covers most of it. The scaffold must align to no other chromosome, and at least one of its ends must be a primary unitig carrying a canonical telomere tract of at least `cap_min_repeats` repeats at the tip. An end that does not qualify stays open, and chromosomes without a qualifying scaffold keep their curated sequence. With a recipe, it drafts a closure approval for each graph end that has one curated placement and a port at the recipe's chromosome end. A `resolved` end qualifies through its finish path; any other end also needs one unique or preferred candidate and a spanning molecule that distinguishes it from competing candidates. The inward anchor is the outermost window of the curated alignment that occurs once in both assemblies. It approves every HiFi gap patch with a valid payload.

Drafted approvals pass the same checks as reviewed ones, so the edit plan can still withhold them. [`assets/auto_approve_policy.json`](assets/auto_approve_policy.json) holds the thresholds. These thresholds favour proposing a join, because a curator can revert a delivered join more easily than recover a missed one. The run records `mode: auto_approved`, the policy checksum and counts in `inputs.json`. `evidence/` holds `auto_recipe.json`, `graph_closure_approvals.json`, `hifi_patch_approvals.json` and `auto_approval_decisions.tsv`; the TSV gives the decision and reason for every chromosome, graph end, patch and read fill. Supplying these files as `graph_recipe`, `graph_approvals` and `hifi_patch_approvals` with `--auto_approve` reproduces the delivery; without `--auto_approve` it reproduces it without the read fills. To revert a join, remove its entry from the approval file and rerun with `-resume`.

With BAM evidence, `--auto_approve` also applies the curation cards' internal gap edits that need no new sequence, as the BAM route does: `INVERT_AND_STITCH` (drop the gap and invert the block), `CLOSE_GAP_COLINEAR` and `EXCISE_DUMMY_GAP` (stitch the flanks), and `EXCISE_OVERLAP_ARTIFACT` (cut the card's `excise_range`). Each edit is cut from the curated reference with its flanks and located in the delivery by that sequence alone, so it applies only when the span and its flanks occur exactly once and no graph closure, patch or finish scaffold changed them; an inverted block may only hold reference sequence, and only unclassified gaps are dropped. An overlap-artifact cut also needs at least `overlap_min_kmer_fraction` of the 31-mers cut on each side to survive within `overlap_slack_bp` beyond the other side, so no sequence that is not duplicated is dropped. Overlapping edits keep the first. Each inversion card rests on one split-read junction, so an inversion is applied only when its block is at most `gap_edits.invert_max_bp` (1 Mb) and the card's split-read fraction is at least `invert_min_read_fraction` (0.5); larger or weaker ones are withheld for review. `evidence/gap_edits.json` and `auto_approval_decisions.tsv` record every card with its reason, and the edits enter the assembly plan so the AGP and the duplication audit see them. Switch a class off under `gap_edits.classes` in the policy to leave its gaps open. `TRANSLOCATE_CONTIG_CANDIDATE` cards are not edits on either route; only the trans-chromosomal resolver's transfer outcomes are, and the graph route does not apply them.

For rows with BAM evidence, `--auto_approve` then lets the read-based resolvers fill what the graph left open. Each chromosome end and gap takes one source, in order of confidence: an accepted graph closure, then a read fill, then the curated reference. A telomere-walker extension or terminal rDNA cassette applies only to an end without an accepted closure whose sequence no other source changed; a capped cassette is preferred to the walker, and at most one fill applies per end. An internal rDNA cassette fills its gap only when unique flanks show that neither a closure nor a HiFi patch changed it. A fill is withheld if the retained tip is already telomeric, if a capping fill leaves the tip open, or if at least a fifth of its non-telomeric 31-mers already occur within 100 kb on the same record, in its graph-sourced sequence or in an earlier fill; this stops a second copy of an rDNA array or subtelomere on one arm. `evidence/read_fallbacks.json` lists every candidate with its decision and, for each fill that reached the check, the measured shared 31-mer fraction and the record regions the shared k-mers fall in, and `assembly_plan.json` marks filled parts as `telomere_walker` or `rdna_cassette`.

## Audit chromosome ends on a curated assembly

`scripts/audit_chromosome_ends.py` takes a curated FASTA, a matching indexed long-read
BAM, and SatelliteProfiler arrays and family monomers. Use `--help` for the required
chromosome names, telomere motif, and optional DELFIES and graph inputs. The script
requires Python with pysam and reports in the input assembly's coordinates.

`ends.tsv` lists physical tip tracts, read support, gaps in the end window, and
places to review. `end_repeat_links.tsv` gives the replicated diagnostic sequence
footprint at each end. `repeat_families.tsv` counts ends with anchored molecules
for the families in the supplied panel. A footprint measures bases observed on a
read and provides a lower bound. `unplaced_ending_candidates.tsv` reports capped
assembly or graph fragments sharing a repeat family. Candidate fragments may be
compatible with several ends. The evidence tables retain read or fragment IDs so
the underlying sequence can be inspected.

The audit writes reports only. The assembly, alignments, and graph remain inputs.

## Credits

`nf-core/pdefinisher` was originally written by **Pablo M. Gonzalez de la Rosa**.

## Citations

If you use `nf-core/pdefinisher` for your analysis, please cite it using the metadata in [`CITATION.cff`](CITATION.cff) and see [`CITATIONS.md`](CITATIONS.md) for the full list of tools used by the pipeline.
