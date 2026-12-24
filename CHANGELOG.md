# nf-core/pdefinisher: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 1.0.0 - Unreleased

First software release of nf-core/pdefinisher.

### Added

- Curated assembly delivery with a reconstructable nuclear FASTA, AGP and component FASTA, plus per-locus edit and evidence reports.
- Whole-genome Hifiasm graph and phased telomere-family evidence through `gfapdefinisher`. The evidence records competing distal placements, assigns confirmed caps, and preserves the distinction between supported rDNA linkage and unresolved repeat assignments.
- Reviewed graph recipes can contribute to the delivery. Both delivery routes publish identified mitochondrial sequence separately (#141).
- The `test` profile exercises a synthetic assembly and indexed BAM. The `test_full` profile uses a checksummed DF5120 validation bundle and can compare fresh deliverables to the frozen example (#138).
- `DELFIES` publishes `breakpoint_foci__S2G.tsv`; `PDE_IDENTIFYPUTATIVEGRS` builds breakpoints from its per-strand support instead of the collapsed `breakpoint_locations.bed`, so reciprocal micro-GRS cuts are kept (#37).
- Per-species publishing now writes to `<species>/analysis/<assembly_name>/pdefinisher/<dir>`; new optional samplesheet column `assembly_name`, required when `per_species_outdir` is set (#35).
- Per-locus graph closure approvals (`graph_approvals` samplesheet column) bound to the reference, primary GFA, and recipe (#127).
- Per-end evidence ledger (#189): `ENDLEDGER` writes `end_ledger/<sample>.end_ledger.tsv` for every graph row with a read source (`hifi_reads`, `bam` or `ont_reads`), whether or not `--auto_approve` is set. Each end of each declared chromosome gets one row with a ladder call (`CAP`, `PROVISIONAL`, `OPEN` or `SATELLITE_PORT`), tract and read counts, the nearest somatic telomere-addition cluster, the molecules crossing it, the expected germline support and the verbatim `patch_source` slice. A somatic telomere-addition site is never a cap, and no end is called `CAP` by exclusion, sort order, k-mer family identity or heuristic candidate pick. New alignments of HiFi reads, ONT reads and unitigs to the input assembly feed it (`MINIMAP2_LEDGER_HIFI`, `MINIMAP2_LEDGER_ONT`, `MINIMAP2_LEDGER_UNITIGS`); telomere-bearing HiFi and ONT reads are scanned for the tract. Thresholds are in `assets/end_ledger_policy.json`; `scripts/score_end_ledger.py` compares a ledger with a reviewed one.

### Changed

- The curated FASTA contains only bases copied verbatim from a named input record (the input assembly, a unitig, a HiFi read or an ONT read) plus N gaps declared in a reviewed recipe. Motif repetition, consensus sequence (abpoa/racon), templated rDNA and stitched tracts are gone, and `gfapdefinisher_handoff.py` fails the task when a delivered base has no recorded source (#187).
- `--auto_approve` is ladder-only (#187): it reads the pipeline's own end ledger and applies an end edit only for a `CAP` row whose read or unitig slice carries the chromosome's own terminal 1 kb exactly once, ends in a tract of at least 30 repeats and has at least two molecules beyond any somatic cluster. Everything else, and every gap edit, is written to `evidence/recipe_proposals.json` and applied only through a reviewed recipe. A samplesheet cannot supply a ledger. `assets/auto_approve_policy.json` carries the ladder thresholds (`min_tract_repeats`, `min_flank_bp`, `min_mapq`, `somatic_cluster_min_reads`, `min_reads_beyond_somatic`).
- `GFAPDEFINISHER` no longer takes walker extensions, rDNA cassettes, gap patches or HiFi patch approvals. Gap edits, `gap_edit_proposals.py` and the `bam_evidence` input are gone: the BAM route feeds no delivery. The `hifi_patch_approvals` samplesheet column is removed.
- `CURATIONSUMMARY` reads graph assessments only; its scorecard and validation inputs are removed. `final_assessment.py` moved to `scripts/`.
- Published `end_ledger/` next to `curated_assembly/` and `bam_evidence/`.
- The BAM route is evidence-only (#188). It keeps the GRS segmentation chain (`DELFIES`, `MOSDEPTH`, `IDENTIFYPUTATIVEGRS`, `MOSDEPTHQUANTIZE`, `GFASTATSGAPS`, `SEGMENTQUANTIZED`, `MOSDEPTHCLASS`) and the terminal evidence (`SOFTCLIPENDS`, `TELOCLIP_EXTRACT`, `TELOMERICJUNCTIONPROFILER`), publishes them under `bam_evidence/`, and emits no curated FASTA or AGP. Only the graph route delivers a FASTA.
- `assets/curation_policy.json` keeps only the sections the remaining modules read (`telomere`, `evidence_floors`, `genomic_architecture`, `pde_segmentation`).

### Removed

- Consensus read fills, approved HiFi gap patches, the sequence duplication audit (superseded by the verbatim delivery guard), the automatic recipe and closure drafting of `--auto_approve`, and the `cap_min_repeats`, fallback and duplication-audit policy keys (#187).

- `CURATIONSYNTHESIS`, `CURATION_RESOLUTION` (`TARGETEDGAPASSEMBLY`, `TELOMEREWALKER`, `RDNACASSETTERESOLVER`, `TRANSCHROMOSOMALLINKRESOLVER`), `ASSEMBLY_SURGERY` (`CURATIONAGPGENERATOR`), `CURATION_EVALUATION`, `CURATION_VALIDATION` and `PDE_CURATED_VALIDATION`, with their module-only helpers (`BGZIPFASTA`, `FILTERCHROMOSOMES`, `HIFIASM`, `SNIFFLES`, `EXTRACTGAPEVIDENCE`, `EXTRACTRDNAREADS`, `ASMFORMATQC`, `RAGTAG_AGPCHECK`, `MODDOTPLOT`). They wrote motif-repeat telomere caps, templated rDNA and consensus gap patches. The `--skip_validation`, `--hifiasm_args` and `--minimap2_align_args` parameters, the blueprint and TSV-contract schemas, and the `blueprint_*`, `scorecard_*`, `validation_*`, `curated_bam`, `curation_audit` and segregated-FASTA outputs are gone (#188, #185).

- Breakpoint motif discovery: `PDE_MOTIF_DISCOVERY` (`MEMECOREGRID`, `PDEMOTIFPROFILER`, `BIPARTITEPROFILER`, `FIMO`, `DELFIESBREAKWINDOWS`), `PDE_RECONNAISSANCE_CORE`, the `recon_motif.nf` entry, `conf/cbm_params.json` and the `--run_motif_discovery` and `--fimo_pvalue_threshold` parameters (#188).

### Fixed

- `ENDLEDGER` no longer calls `CAP` for telomere on the input tip without read support, for ends that reads continue past, for possible somatic breaks with few reads, or on one telomere molecule. ONT-miscalled telomere is not counted, and patches prefer unitig and HiFi sequence over ONT (#194).
- The cohort summary's key-indicator table reports `n/a` for baselines and BAM-derived metrics that no sample provides, instead of `0 gaps resolved (100.0%)`, `+0 ends`, `0 scaffolds assimilated` and `+0 bp` deltas on graph-only cohorts; the Finished Genomes baseline no longer repeats the curated count, and `gap_reduction_pct` is `null` when no sample reports baseline gaps (#175).
- Workflow outputs now honour `--outdir` instead of landing in `./results` (#72).
- Graph rows with `ont_reads` align them to the primary and raw unitig graphs in dedicated 16-CPU `MINIMAP2_ONT`/`MINIMAP2_RAW_ONT` tasks; `GFAPDEFINISHER` no longer runs whole-genome read alignment, which hit the queue run limit on large ONT datasets (#158).
- Graph rows without a recipe or approvals (discovery mode) publish `graph_evidence/` only; they no longer emit the unedited input as `curated_assembly/<sample>.curated.*` or feed a 0.0% final assessment into `CURATIONSUMMARY` (#159).
