# Synthetic BAM-route smoke test

The assembly and HiFi-like alignments were generated with `python3 generate.py`
and SAMtools 1.23. The fixture uses three generated chromosomes with terminal
repeats, a mitochondrial scaffold, and a matching coordinate-sorted BAM and index. It contains no sampled
biological reads and is distributed under the repository's MIT license.

Run the small test from any launch directory using the workflow's `test` profile.
The pipeline test checks the nuclear assembly, AGP, mitochondrial FASTA and cohort summary.
