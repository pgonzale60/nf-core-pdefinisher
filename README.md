# nf-core/pdefinisher

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-3.5.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/3.5.2)

## Introduction

**nf-core/pdefinisher** is a bioinformatics pipeline for **evidence-based chromosome-end finishing and programmed DNA elimination (PDE) analysis** in species undergoing chromatin diminution.

In species with PDE, mixed germline and somatic sequencing libraries complicate assembly at elimination boundaries, internal satellite gaps and chromosome ends. `nf-core/pdefinisher` takes a curated assembly and the HiFi reads aligned to it, and reports the evidence at every chromosome end. It does not edit the assembly yet; edits limited to supported ends are tracked in [#198](https://github.com/pgonzale60/nf-core-pdefinisher/issues/198).

### Pipeline architecture

The pipeline publishes evidence and never writes a FASTA. `PDE_RECONNAISSANCE` publishes to `bam_evidence/` and `END_LEDGER` to `end_ledger/`:

1. **GRS segmentation** — `DELFIES` neo-telomere breakpoints, `mosdepth` coverage, `RED` repeats, `IDENTIFYPUTATIVEGRS`, `MOSDEPTHQUANTIZE`, `GFASTATSGAPS`, `SEGMENTQUANTIZED` and `MOSDEPTHCLASS`. `<assembly_name>.pde_segments.bed` classifies each region as core, germline-restricted (GRS) or uncertain.
2. **Chromosome-end evidence** — soft-clipped end reads (`SOFTCLIPENDS`), teloclip overhangs (`TELOCLIP_EXTRACT`) and telomeric junction profiling (`TELOMERICJUNCTIONPROFILER`).
3. **Per-end ledger** — one evidence-based call per chromosome end (`ENDLEDGER`), from the HiFi reads and from unitigs assembled from the telomere-bearing reads (`HIFIASM`).

## Usage

### Samplesheet Input

Provide one row per sample in a CSV or TSV, with the assembly and HiFi reads aligned to that exact assembly:

```csv
sample,assembly,bam,bai,chromosomes,assembly_name
oscheius_onirici,/path/to/curated.fa.gz,/path/to/hifi.bam,/path/to/hifi.bam.bai,I;II;III;IV;V;X,nxOscOnir1.1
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

## Per-end ledger

Every sample gets `end_ledger/<sample>.end_ledger.tsv`, with one row for each end of each declared chromosome. The HiFi reads, and unitigs assembled from the telomere-bearing HiFi reads, are aligned to the input assembly and go through the same checks. `CAP` needs at least two uniquely anchored molecules that end in telomere, no pair of molecules continuing past that point, and germline evidence: molecules beyond a somatic telomere-addition cluster, or depth just inside the site well below the chromosome median. A read counts for the end that holds its innermost uniquely placed segment, so ends that share a repeat do not share reads. Telomere already present on the input tip is tested the same way. A site that could be a somatic break, a single molecule or a unitig alone is `PROVISIONAL`; everything else is `OPEN`. No end is called `CAP` by exclusion or repeat similarity. `OPEN` means the reads do not settle the end, not that no telomere exists.

`patch_source` names the sequence a `CAP` would copy, as `<read|unitig|frozen>:<record_id>:<start>-<end>:<+|->`. [`assets/end_ledger_policy.json`](assets/end_ledger_policy.json) holds every threshold. `scripts/score_end_ledger.py` compares a ledger with a reviewed one.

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
