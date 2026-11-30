# Release validation

The `test` profile runs a small synthetic assembly and matching HiFi-like BAM.
The `test_full` profile runs a frozen DF5120 case with whole-genome graphs,
phased telomere families, ONT alignments and a HiFi BAM. Run both profiles from
a fresh launch directory when validating a software release.

## Small test

```bash
nextflow run /path/to/pdefinisher -profile test,docker --outdir smoke-results
```

The fixture and its generation instructions are in
[`tests/fixtures/smoke`](../tests/fixtures/smoke/README.md). The pipeline test
checks the nuclear FASTA, validated AGP, component FASTA and cohort row.

## DF5120 full test

Unpack the versioned dataset into a directory named `df5120-validation` in the
launch directory. The bundle contains `samplesheet.csv`, `inputs/`,
`example/`, `MANIFEST.json` and `SHA256SUMS`. The input columns resolve to
files beside the samplesheet. The manifest identifies the benchmark assembly,
software revisions, file hashes and expected summary fields.

The bundle manifest identifies the exact curated assembly, graphs, alignments
and review inputs used for validation. Public records for DF5120 include the
reference assembly GCA_932521415.1, PacBio run ERR8282833 and ONT run ERR10796205.
[Assembly project](https://www.ncbi.nlm.nih.gov/bioproject/813104),
[PacBio run](https://www.ebi.ac.uk/ena/browser/view/ERR8282833),
[ONT run](https://www.ebi.ac.uk/ena/browser/view/ERR10796205).

Use the release checkout and its pinned graph runtime. Set `--gfapdefinisher` if
the executable is provided at a custom path. The graph worker must be able to
run it together with minimap2 and seqkit under the selected execution profile.

```bash
python3 /path/to/pdefinisher/scripts/verify_release_example.py df5120-validation
nextflow run /path/to/pdefinisher -profile test_full,singularity --outdir full-results
python3 /path/to/pdefinisher/scripts/verify_release_example.py df5120-validation --results full-results
```

DF5120 exercises reviewed graph replay and a separately approved HiFi gap
patch. The result credits known chromosome II rDNA flanking linkage and reports
the unresolved chromosome III distal assignment. The verifier compares the
nuclear FASTA, AGP, components, mitochondrial FASTA and applied HiFi patch to
the frozen example and checks the final assembly summary. The example reports remain available
without rerunning the workflow.

The [DF5120 comparison](df5120_end_benchmark.md) measures candidate placements
against Hifiasm. The PS1017 BAM-only determinism comparison uses independent
runs with identical inputs and compares each final FASTA and validated AGP.
