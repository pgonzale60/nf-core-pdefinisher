"""Verify a frozen DF5120 bundle and optionally check a fresh workflow delivery."""

import argparse
import json
from pathlib import Path

from package_reviewed_assembly import sha256, validate_layout


def verify_bundle(bundle):
    manifest = json.loads((bundle / "MANIFEST.json").read_text())
    if manifest["version"] != 1 or manifest["specimen"] != "DF5120":
        raise ValueError("Expected a version 1 DF5120 validation manifest")
    hashes = {}
    for entry in manifest["files"]:
        relative = Path(entry["path"])
        if relative.is_absolute() or ".." in relative.parts or relative in hashes:
            raise ValueError(f"Invalid or duplicate bundle path: {relative}")
        path = bundle / relative
        expected = entry["sha256"]
        if path.stat().st_size != entry["bytes"] or sha256(path) != expected:
            raise ValueError(f"Bundle checksum mismatch: {relative}")
        hashes[relative] = expected
    return manifest, hashes


def applied_patches(path):
    report = json.loads(path.read_text())
    return {patch["gap_id"]: patch for patch in report["patches"] if patch["status"] == "applied"}


def verify_results(results, bundle, manifest, hashes):
    expected = manifest["expected"]
    sample = expected["sample"]
    report = json.loads((results / "curation_summary/cohort.curation_summary.json").read_text())
    [observed] = report["samples"]
    mismatches = {k: (value, observed.get(k)) for k, value in expected.items() if observed.get(k) != value}
    if mismatches:
        raise ValueError(f"DF5120 summary fields disagree with the frozen example: {mismatches}")

    graph = results / "curated_assembly" / sample / "graph_evidence"
    delivery = graph / "assembly"
    for name in ("assembly.fasta", "assembly.agp", "components.fasta", "mitochondrial.fasta"):
        if sha256(delivery / name) != hashes[Path("example") / name]:
            raise ValueError(f"DF5120 delivery checksum mismatch: {name}")
    validate_layout(delivery / "assembly.fasta", delivery)
    expected_patches = applied_patches(bundle / "example/hifi_gap_patches.json")
    observed_patches = applied_patches(graph / "evidence/hifi_gap_patches.json")
    if not expected_patches or observed_patches != expected_patches:
        raise ValueError("DF5120 applied HiFi patches disagree with the frozen example")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path, help="Directory containing the DF5120 validation manifest")
    parser.add_argument("--results", type=Path, help="Directory produced by the test_full profile")
    args = parser.parse_args()
    manifest, hashes = verify_bundle(args.bundle)
    print(f"Verified {len(hashes)} frozen DF5120 files")
    if args.results:
        verify_results(args.results, args.bundle, manifest, hashes)
        print("DF5120 assembly, mitochondrial FASTA, applied HiFi patches and cohort summary match the frozen example")


if __name__ == "__main__":
    main()
