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
- `recon_motif.nf`: entry running `PDE_RECONNAISSANCE` and `PDE_MOTIF_DISCOVERY` (GRS, DELFIES, MEME/FIMO) without assembly surgery, evaluation or validation (#27).
- `PDE_MOTIF_DISCOVERY`: core grid and auxiliary stage synced from `nf-core-cbmdiscovery` (SSOT-driven radii/widths, header-derived distal background, `REJECTED_TELOMERIC_ECHO` filter); aux telomere repeat taken from `meta.telomere_repeat` (#31).
- Per-species publishing now writes to `<species>/analysis/<assembly_name>/pdefinisher/<dir>`; new optional samplesheet column `assembly_name`, required when `per_species_outdir` is set (#35).
- `recon_motif.nf` is the standalone recon + motif entry (assembly + BAM in; mosdepth outputs, CBM motifs and DELFIES S2G out); the reconnaissance core now runs `MOSDEPTHCLASS` and no longer runs `SOFTCLIPENDS`, and mosdepth outputs are published (#70).
- Per-locus graph closure approvals (`graph_approvals` samplesheet column) bound to the reference, primary GFA, and recipe; approved closures supersede overlapping BAM end edits while approved HiFi gap patches keep their liftover checks (#127).
- `--auto_approve` delivers graph rows in one pass: it drafts a finish-scaffold recipe, per-end closure approvals and HiFi patch approvals that still pass every existing veto, and records them with per-item decisions in `graph_evidence/evidence/` for replay. A finish scaffold that reaches one telomere still contributes that end; this needs the `gfapdefinisher` container `sha256:2cc79397…` (gfapdefinisher #89) (#160).
- With `--auto_approve`, graph rows with BAM evidence fill ends and rDNA gaps the graph left open with telomere-walker extensions and rDNA cassettes. Graph closures keep precedence, one fill applies per end, and fills that would repeat telomere, rDNA or other sequence already on the arm are withheld (`read_fallbacks.json`) (#164). `read_fallbacks.json` also records each judged fill's measured shared 31-mer fraction and where on the record the shared k-mers fall (#165).
- Closure approvals accept a `resolved` graph end (finish path already reaching its telomeric unitig) without spanning molecules when the approved port is that end's horizon port, so `--auto_approve` delivers scaffold-continuous ends from the graph; a graph end placed on several curated ends no longer blocks the end placed there alone; telomere checks in auto mode now require a canonical tract at the tip instead of scattered motif copies (#164).
- Every graph delivery is audited against its input for sequence duplicated by curation edits (`scripts/duplication_audit.py`, thresholds under `duplication_audit` in `assets/auto_approve_policy.json`). Only the sequence around joins is audited: windows of `seam_window_bp` (20 kb) around every plan part boundary and finish-scaffold component junction, plus the whole span of inserted read fills and HiFi patches, are mapped to the delivery and the input, so run time does not grow with genome repetitiveness. Runs of at least 2 kb whose copy number in the delivery exceeds the input's, direct or inverted, on the same record or across records, that touch a join or lie in an inserted part are attributed to the assembly-plan part that supplies them and written to `evidence/duplication_audit.json`/`.tsv`, `introduced_duplications` in `final_assembly_assessment.json` and a column of the `CURATIONSUMMARY` table. Repeats already present in the input, terminal telomere tracts, repeat families and satellites (6 or more copies) and rDNA cassette fills are not flagged; gains inside one assembled piece away from joins are not audited. The audit is report-only and never alters the delivery (#167, #169).
- An applied telomere-walker read fill that carries at least 95% of an unplaced or unlocalised record at 95% identity places it: the record leaves the delivered FASTA, AGP and plan and is listed under `placed_records` in `read_fallbacks.json` and `assembly_plan.json` (thresholds `placed_record_fraction` and `placed_record_identity` in the policy `fallback` section). Records are assigned to a fill longest first and each must claim its own fill interval (at most 10% overlap with longer placed records), and rDNA cassette fills never place records. Partly contained records stay in the delivery and stay visible to the duplication audit, which now tiles the whole span of every inserted part (#171).

### Fixed

- `TARGETEDGAPASSEMBLY` and `TELOMEREWALKER` now receive the reference `.fai` from `BGZIPFASTA`. Without it, `samtools faidx` rebuilt the indexes inside each task and rewrote `BGZIPFASTA`'s `.gzi` through the staged symlink, which changed its mtime, so both engines missed the cache on every `-resume`.
- Workflow outputs now honour `--outdir` instead of landing in `./results` (#72).
- Graph rows with `ont_reads` align them to the primary and raw unitig graphs in dedicated 16-CPU `MINIMAP2_ONT`/`MINIMAP2_RAW_ONT` tasks; `GFAPDEFINISHER` no longer runs whole-genome read alignment, which hit the queue run limit on large ONT datasets (#158).
- Graph rows without a recipe or approvals (discovery mode) publish `graph_evidence/` only; they no longer emit the unedited input as `curated_assembly/<sample>.curated.*` or feed a 0.0% final assessment into `CURATIONSUMMARY` (#159).
