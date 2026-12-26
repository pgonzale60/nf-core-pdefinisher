# nf-core/pdefinisher: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 1.0.0 - Unreleased

First software release of nf-core/pdefinisher.

### Added

- The `test` profile exercises a synthetic assembly and indexed BAM.
- `DELFIES` publishes `breakpoint_foci__S2G.tsv`; `PDE_IDENTIFYPUTATIVEGRS` builds breakpoints from its per-strand support instead of the collapsed `breakpoint_locations.bed`, so reciprocal micro-GRS cuts are kept (#37).
- Per-species publishing now writes to `<species>/analysis/<assembly_name>/pdefinisher/<dir>`; new optional samplesheet column `assembly_name`, required when `per_species_outdir` is set (#35).
- Per-end evidence ledger (#189, #195, #197): every sample with an assembly and a HiFi BAM gets `end_ledger/<sample>.end_ledger.tsv`, with one row per end of each declared chromosome. It answers separately whether the telomere is real, whether the germline chromosome ends there, and whether reads link the tip to its chromosome, and names the data that would settle the rest. Evidence comes from the HiFi reads and from unitigs assembled from the telomere-bearing HiFi reads.
- `ENDLEDGER` calls a germline end `supported` only when reads run through the nearest somatic break to the telomere, and `depth_only` when low depth is the only evidence. The depth window stops at the next break (#203).
- `ENDLEDGER` reports a second telomere that reads reach beyond an input telomere as the end, does not count symmetric fold-back reads or reads of another end as continuing, gives outer sequence shared between ends to at most one of them, and reports where the remaining continuing reads align (#208).
- `scripts/planted_end_controls.py` plants chromosome ends with a known answer in real data and counts the wrong ledger answers (#197).

### Changed

- The pipeline publishes evidence and writes no FASTA or AGP (#188). It keeps the GRS segmentation chain (`DELFIES`, `MOSDEPTH`, `IDENTIFYPUTATIVEGRS`, `MOSDEPTHQUANTIZE`, `GFASTATSGAPS`, `SEGMENTQUANTIZED`, `MOSDEPTHCLASS`) and the terminal evidence (`SOFTCLIPENDS`, `TELOCLIP_EXTRACT`, `TELOMERICJUNCTIONPROFILER`), publishes them under `bam_evidence/`.
- `assets/curation_policy.json` keeps only the sections the remaining modules read (`telomere`, `evidence_floors`, `genomic_architecture`, `pde_segmentation`).

### Removed

- The whole-genome GFA route (#196): `GFAPDEFINISHER`, its prerequisites and handoff scripts, `--auto_approve`, `CURATIONSUMMARY`, and the `gfa`, `end_archive`, `raw_gfa`, `tiara`, `barrnap`, `ont_*`, `hifi_reads` and `graph_*` samplesheet columns. `bam` is now required.

- `CURATIONSYNTHESIS`, `CURATION_RESOLUTION` (`TARGETEDGAPASSEMBLY`, `TELOMEREWALKER`, `RDNACASSETTERESOLVER`, `TRANSCHROMOSOMALLINKRESOLVER`), `ASSEMBLY_SURGERY` (`CURATIONAGPGENERATOR`), `CURATION_EVALUATION`, `CURATION_VALIDATION` and `PDE_CURATED_VALIDATION`, with their module-only helpers (`BGZIPFASTA`, `FILTERCHROMOSOMES`, `SNIFFLES`, `EXTRACTGAPEVIDENCE`, `EXTRACTRDNAREADS`, `ASMFORMATQC`, `RAGTAG_AGPCHECK`, `MODDOTPLOT`). They wrote motif-repeat telomere caps, templated rDNA and consensus gap patches. The `--skip_validation` and `--minimap2_align_args` parameters, the blueprint and TSV-contract schemas, and the `blueprint_*`, `scorecard_*`, `validation_*`, `curated_bam`, `curation_audit` and segregated-FASTA outputs are gone (#188, #185).

- Breakpoint motif discovery: `PDE_MOTIF_DISCOVERY` (`MEMECOREGRID`, `PDEMOTIFPROFILER`, `BIPARTITEPROFILER`, `FIMO`, `DELFIESBREAKWINDOWS`), `PDE_RECONNAISSANCE_CORE`, the `recon_motif.nf` entry, `conf/cbm_params.json` and the `--run_motif_discovery` and `--fimo_pvalue_threshold` parameters (#188).

### Fixed

- `ENDLEDGER` no longer accepts telomere on the input tip without read support, ends that reads continue past, possible somatic breaks, or a single telomere molecule. ONT-miscalled telomere is not counted, and patches prefer unitig and HiFi sequence over ONT (#194).
- `ENDLEDGER` keeps telomere-ending reads whose tail also aligns to another locus, and counts each read only at the end that holds its innermost uniquely placed segment (#195).
- Workflow outputs now honour `--outdir` instead of landing in `./results` (#72).
