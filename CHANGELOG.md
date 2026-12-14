# nf-core/pdefinisher: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 1.0.0 - Unreleased

First software release of nf-core/pdefinisher.

### Added

- Curated assembly delivery with a reconstructable nuclear FASTA, AGP and component FASTA, plus per-locus edit and evidence reports.
- Whole-genome Hifiasm graph and phased telomere-family evidence through `gfapdefinisher`. The evidence records competing distal placements, assigns confirmed caps, and preserves the distinction between supported rDNA linkage and unresolved repeat assignments.
- Reviewed graph recipes and approved HiFi gap patches can contribute to the same delivery. Both delivery routes publish identified mitochondrial sequence separately (#141).
- The `test` profile exercises a synthetic assembly and indexed BAM. The `test_full` profile uses a checksummed DF5120 validation bundle and can compare fresh deliverables to the frozen example (#138).
- `DELFIES` publishes `breakpoint_foci__S2G.tsv`; `PDE_IDENTIFYPUTATIVEGRS` builds breakpoints from its per-strand support instead of the collapsed `breakpoint_locations.bed`, so reciprocal micro-GRS cuts are kept (#37).
- Per-species publishing now writes to `<species>/analysis/<assembly_name>/pdefinisher/<dir>`; new optional samplesheet column `assembly_name`, required when `per_species_outdir` is set (#35).
- Per-locus graph closure approvals (`graph_approvals` samplesheet column) bound to the reference, primary GFA, and recipe; approved closures supersede overlapping BAM end edits while approved HiFi gap patches keep their liftover checks (#127).
- `--auto_approve` delivers graph rows in one pass: it drafts a finish-scaffold recipe, per-end closure approvals and HiFi patch approvals that still pass every existing veto, and records them with per-item decisions in `graph_evidence/evidence/` for replay. A finish scaffold that reaches one telomere still contributes that end; this needs the `gfapdefinisher` container `sha256:2cc79397…` (gfapdefinisher #89) (#160).
- Closure approvals accept a `resolved` graph end (finish path already reaching its telomeric unitig) without spanning molecules when the approved port is that end's horizon port, so `--auto_approve` delivers scaffold-continuous ends from the graph; a graph end placed on several curated ends no longer blocks the end placed there alone; telomere checks in auto mode now require a canonical tract at the tip instead of scattered motif copies (#164).
- Every graph delivery is audited against its input for sequence duplicated by curation edits (`scripts/duplication_audit.py`, thresholds under `duplication_audit` in `assets/auto_approve_policy.json`). Only the sequence around joins is audited: windows of `seam_window_bp` (20 kb) around every plan part boundary and finish-scaffold component junction, plus the whole span of inserted read fills and HiFi patches, are mapped to the delivery and the input, so run time does not grow with genome repetitiveness. Runs of at least 2 kb whose copy number in the delivery exceeds the input's, direct or inverted, on the same record or across records, that touch a join or lie in an inserted part are attributed to the assembly-plan part that supplies them and written to `evidence/duplication_audit.json`/`.tsv`, `introduced_duplications` in `final_assembly_assessment.json` and a column of the `CURATIONSUMMARY` table. Repeats already present in the input, terminal telomere tracts, repeat families and satellites (6 or more copies) and rDNA cassette fills are not flagged; gains inside one assembled piece away from joins are not audited. The audit is report-only and never alters the delivery (#167, #169).

### Changed

- The BAM route is evidence-only (#188). It keeps the GRS segmentation chain (`DELFIES`, `MOSDEPTH`, `IDENTIFYPUTATIVEGRS`, `MOSDEPTHQUANTIZE`, `GFASTATSGAPS`, `SEGMENTQUANTIZED`, `MOSDEPTHCLASS`) and the terminal evidence (`SOFTCLIPENDS`, `TELOCLIP_EXTRACT`, `TELOMERICJUNCTIONPROFILER`), publishes them under `bam_evidence/`, and emits no curated FASTA or AGP. Only the graph route delivers a FASTA.
- `assets/curation_policy.json` keeps only the sections the remaining modules read (`telomere`, `evidence_floors`, `genomic_architecture`, `pde_segmentation`).

### Removed

- `CURATIONSYNTHESIS`, `CURATION_RESOLUTION` (`TARGETEDGAPASSEMBLY`, `TELOMEREWALKER`, `RDNACASSETTERESOLVER`, `TRANSCHROMOSOMALLINKRESOLVER`), `ASSEMBLY_SURGERY` (`CURATIONAGPGENERATOR`), `CURATION_EVALUATION`, `CURATION_VALIDATION` and `PDE_CURATED_VALIDATION`, with their module-only helpers (`BGZIPFASTA`, `FILTERCHROMOSOMES`, `HIFIASM`, `SNIFFLES`, `EXTRACTGAPEVIDENCE`, `EXTRACTRDNAREADS`, `ASMFORMATQC`, `RAGTAG_AGPCHECK`, `MODDOTPLOT`). They wrote motif-repeat telomere caps, templated rDNA and consensus gap patches. The `--skip_validation`, `--hifiasm_args` and `--minimap2_align_args` parameters, the blueprint and TSV-contract schemas, and the `blueprint_*`, `scorecard_*`, `validation_*`, `curated_bam`, `curation_audit` and segregated-FASTA outputs are gone (#188, #185).

- Breakpoint motif discovery: `PDE_MOTIF_DISCOVERY` (`MEMECOREGRID`, `PDEMOTIFPROFILER`, `BIPARTITEPROFILER`, `FIMO`, `DELFIESBREAKWINDOWS`), `PDE_RECONNAISSANCE_CORE`, the `recon_motif.nf` entry, `conf/cbm_params.json` and the `--run_motif_discovery` and `--fimo_pvalue_threshold` parameters (#188).

### Fixed

- The cohort summary's key-indicator table reports `n/a` for baselines and BAM-derived metrics that no sample provides, instead of `0 gaps resolved (100.0%)`, `+0 ends`, `0 scaffolds assimilated` and `+0 bp` deltas on graph-only cohorts; the Finished Genomes baseline no longer repeats the curated count, and `gap_reduction_pct` is `null` when no sample reports baseline gaps (#175).
- Workflow outputs now honour `--outdir` instead of landing in `./results` (#72).
- Graph rows with `ont_reads` align them to the primary and raw unitig graphs in dedicated 16-CPU `MINIMAP2_ONT`/`MINIMAP2_RAW_ONT` tasks; `GFAPDEFINISHER` no longer runs whole-genome read alignment, which hit the queue run limit on large ONT datasets (#158).
- Graph rows without a recipe or approvals (discovery mode) publish `graph_evidence/` only; they no longer emit the unedited input as `curated_assembly/<sample>.curated.*` or feed a 0.0% final assessment into `CURATIONSUMMARY` (#159).
