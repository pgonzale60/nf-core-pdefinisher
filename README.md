# nf-core/pdefinisher

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.5.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.5.2)

## Introduction

**nf-core/pdefinisher** is a bioinformatics pipeline for **automated T2T finishing, gap resolution, and programmed DNA elimination (PDE) analysis** in species undergoing chromatin diminution.

In species with PDE, mixed germline and somatic sequencing libraries complicate assembly at elimination boundaries, internal satellite gaps and chromosome ends. `nf-core/pdefinisher` evaluates an existing assembly, applies supported edits and records the evidence for unresolved regions. It delivers a nuclear FASTA with a reconstructable AGP and component FASTA.

### Pipeline architecture

The graph-assisted route projects phased telomere families onto the whole-genome GFA and curated FASTA. `gfapdefinisher` reports competing paths and the molecules supporting each candidate. The pipeline builds a per-end evidence ledger and applies an end edit only where the ledger proves a telomere cap with verbatim read or unitig sequence; reviewed graph edits replay through a recipe. The BAM route (assembly plus aligned BAM) is evidence-only: it never edits a FASTA and emits no curated FASTA or AGP. `PDE_RECONNAISSANCE` publishes to `bam_evidence/`:

1. **GRS segmentation** — `DELFIES` neo-telomere breakpoints, `mosdepth` coverage, `RED` repeats, `IDENTIFYPUTATIVEGRS`, `MOSDEPTHQUANTIZE`, `GFASTATSGAPS`, `SEGMENTQUANTIZED` and `MOSDEPTHCLASS`. `<assembly_name>.pde_segments.bed` classifies each region as core, germline-restricted (GRS) or uncertain.
2. **Chromosome-end evidence** — soft-clipped end reads (`SOFTCLIPENDS`), teloclip overhangs (`TELOCLIP_EXTRACT`) and telomeric junction profiling (`TELOMERICJUNCTIONPROFILER`).

Only the graph route can deliver a curated FASTA.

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

## Package a reviewed assembly

Run `python3 scripts/package_reviewed_assembly.py --help` to package an accepted
FASTA without editing it. The package contains the original FASTA, AGP, component
FASTA, an end inventory, unresolved join coordinates, and checksums. The script
verifies that the AGP and components reconstruct the input sequence. Components
are slices of the reviewed FASTA. An optional reviewed recipe can preserve source
graph and read evidence if its expected FASTA checksum matches.

## Graph-based curation

The main workflow runs `gfapdefinisher` for rows with `gfa` and `end_archive`. Run it with an environment that provides Python 3, `gfapdefinisher`, minimap2, and seqkit. Set `--gfapdefinisher` to select a specific installed executable. The archive is the output directory of the telomeric read clustering workflow. Optional samplesheet columns are `raw_gfa`, `tiara`, `barrnap`, `ont_reads`, `ont_paf`, `raw_ont_paf`, `hifi_reads`, `graph_recipe` and `graph_approvals`. The `ont_paf` alignments must use the primary unitig graph as the reference. Supply `raw_ont_paf` to reuse alignments to `raw_gfa`. When `ont_reads` are supplied without these PAFs, the workflow aligns them to the primary and raw unitig graphs in dedicated 16-CPU `MINIMAP2_ONT` and `MINIMAP2_RAW_ONT` tasks. `gfapdefinisher` itself never aligns reads; it uses `ont_reads` and `hifi_reads` only to look up read sequence. A reviewed recipe can draw sequence from the raw GFA, the curated FASTA, and original HiFi or ONT reads. Every delivered base is a verbatim slice of a named input record (the curated FASTA, a unitig, a HiFi read or an ONT read) or sits in an N gap that a reviewed recipe declares; the handoff fails the task otherwise. No motif is repeated, no consensus is built and no tract is stitched from several records.

`gfapdefinisher` proposes paths from the graph. The workflow projects telomere-family consensuses onto both graphs and the curated assembly, records competing placements, and retains local haplotype patterns and original molecule IDs. It passes the [phased-end evidence bundle](docs/phased_end_evidence.md) to executables that support `--end-evidence`. With a compatible executable and `raw_gfa`, it also searches the raw graph, using the ONT alignments to the raw graph when available. The resulting `graph/end_candidates.json` separates phased families, one-sided anchors and molecules that span the proposed junction. It retains competing placements and rDNA linkage evidence.

Without `graph_recipe`, approvals or `--auto_approve`, the run is in discovery mode: it publishes only `curated_assembly/<sample>/graph_evidence/` (proposals, `curation_edit_plan.json` and `curated_end_review.tsv` against the input ends). It publishes no curated FASTA, AGP, component FASTA or final assessment, and the sample is absent from the cohort curation summary. With a recipe alone, it verifies and replays the reviewed nuclear assembly and retains curated records outside the recipe, such as the mitochondrial scaffold. With a recipe and `graph_approvals`, it retains the curated assembly and applies only the approved terminal slices. The workflow round-trips the delivery FASTA against its component AGP. Rows with a BAM and no `gfa` run the evidence-only BAM route and never deliver a FASTA.

The workflow publishes identified mitochondrial records such as `scaffold_MT` to `mitochondrial_assembly/<sample>.mitochondrial.fasta`. The nuclear FASTA, AGP and component FASTA are published together in `curated_assembly/`.

A graph row that also supplies `assembly_name` and a BAM aligned to the input FASTA additionally publishes the BAM-route evidence under `bam_evidence/`; that evidence does not edit the delivery.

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

An approval of a join requires typed spanning evidence. At least one of the listed molecules must distinguish the chosen port from its competitors. A `resolved` end in `end_catalog.tsv` needs no join: its finish path already reaches the telomeric unitig, so its approval needs no `molecule_ids` when the chosen port is that end's `horizon_port`. The chosen port must match the outward-facing source of the reviewed end, and the anchor must occur once in both the curated and reviewed chromosome. The workflow copies only the sequence outside the validated anchor from the recipe. It preserves the rest of the curated assembly and flags withheld and unapproved ends in `curation_edit_plan.json` and `curated_end_review.tsv`. An empty `closures` list keeps all curated ends.

The graph evidence bundle includes `curated_end_review.tsv`, `graph_end_proposals.tsv`, and `family_placements.tsv`. `sequence_gaps.tsv` records both linkage and missing sequence. For an anchored rDNA array the flanking connection is supported, while the sequence and copy order within the array remain unresolved. `unresolved_joins.tsv` records gaps with unresolved or unassessed linkage, including tandem repeats with competing distal placements.

### Per-end ledger and `--auto_approve`

Every graph row with at least one read source (`hifi_reads`, a `bam` or `ont_reads`) gets a per-end ledger, `end_ledger/<sample>.end_ledger.tsv`, with one row for each end of each declared chromosome. The ledger aligns the HiFi and ONT reads and the primary unitigs to the input assembly (`MINIMAP2_LEDGER_*`), scans telomere-bearing reads for the telomere tract (`FISHTELOMERICREADS`) and applies the decision ladder in `ENDLEDGER`. `CAP` needs at least two uniquely anchored molecules that end in telomere, no pair of molecules continuing past that point, and germline evidence: molecules beyond a somatic telomere-addition cluster, or depth just inside the site well below the chromosome median. Telomere already present on the input tip is tested the same way. A site that could be a somatic break, a single molecule or a unitig alone is `PROVISIONAL`; satellite or exclusion evidence gives at most `SATELLITE_PORT`; everything else is `OPEN`. No end is called `CAP` by exclusion, sort order, k-mer family identity or a heuristic candidate pick. A row carries `call`, `tract_repeats`, `crossing_reads`, `tract_ended_reads`, `expected_support`, `somatic_cluster`, `terminal_structure` and a `patch_source` of the form `<read|unitig|frozen>:<record_id>:<start>-<end>:<+|->`. Its `status` is always `proposed`. `rdna_gap` is always `no`. [`assets/end_ledger_policy.json`](assets/end_ledger_policy.json) holds every threshold. A graph row with only `end_archive` and no read source has no ledger evidence and gets no ledger. `scripts/score_end_ledger.py` compares a ledger with a reviewed one.

With `--auto_approve`, `GFAPDEFINISHER` reads the pipeline's own ledger. It applies an end edit only for a `CAP` row whose `patch_source` is a read or unitig record, whose tract has at least `min_tract_repeats` (30) repeats, with at least two molecules beyond any somatic cluster (`crossing_reads`), and whose slice carries the chromosome's own terminal `min_flank_bp` (1000) exactly once and ends in the tract. Only the slice bytes beyond the chromosome tip are added. The handoff then verifies that every delivered base is a recorded source slice or a declared N gap. Every other end, including each `PROVISIONAL` row, goes to `evidence/recipe_proposals.json` for review; apply one only through a reviewed `graph_recipe` and `gfapdefinisher curate`. A samplesheet cannot supply a ledger, so a hand-written ledger cannot bypass the ladder. [`assets/auto_approve_policy.json`](assets/auto_approve_policy.json) holds the thresholds. The run records `mode: auto_approved`, the policy checksum and the applied and proposed counts in `inputs.json`; `evidence/end_ledger.tsv`, `auto_approval_decisions.tsv` and `recipe_proposals.json` record every decision and its reason. Without `--auto_approve` the ledger is published and nothing is applied.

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
