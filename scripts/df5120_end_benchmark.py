#!/usr/bin/env python3
"""Compare DF5120 chromosome-end evidence on a fixed curated coordinate system."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import time
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from package_reviewed_assembly import read_fasta, sha256, terminal_repeats


def open_text(path):
    return gzip.open(path, "rt") if Path(path).suffix == ".gz" else open(path)


def extract_gfa(path, output):
    with open_text(path) as stream, output.open("w") as out:
        for line in stream:
            if line.startswith("S\t"):
                _, name, sequence, *_ = line.rstrip("\n").split("\t")
                if sequence == "*":
                    raise ValueError(f"Missing sequence for {name} in {path}")
                out.write(f">{name}\n{sequence}\n")


def split_reads(source, output):
    """Split original molecules before inspecting their alignments or outcomes."""
    seen = set()
    with (output / "discovery.fasta").open("w") as discover, (output / "read_folds.tsv").open("w") as ledger:
        ledger.write("molecule\tfold\n")
        for name, seq in read_fasta(source):
            if name in seen:
                raise ValueError(f"Duplicate original ONT molecule: {name}")
            seen.add(name)
            is_discovery = hashlib.sha256(name.encode()).digest()[0] % 2 == 0
            ledger.write(f"{name}\t{'discovery' if is_discovery else 'holdout'}\n")
            if is_discovery:
                discover.write(f">{name}\n{seq}\n")
    return seen


@dataclass(frozen=True)
class Hit:
    read: str
    qlength: int
    start: int
    end: int
    strand: str
    target: str
    tlength: int
    tstart: int
    tend: int
    identity: float
    mapq: int

    @classmethod
    def from_paf(cls, line):
        q, ql, qs, qe, strand, t, tl, ts, te, matches, columns, mapq, *_ = line.split("\t")
        return cls(
            q, int(ql), int(qs), int(qe), strand, t, int(tl), int(ts), int(te), int(matches) / int(columns), int(mapq)
        )


def run(command, steps, name, output=None):
    start = time.monotonic()
    if output is None:
        subprocess.run(command, check=True)
    else:
        with output.open("w") as stream:
            subprocess.run(command, stdout=stream, check=True)
    steps[name] = {"command": command, "wall_seconds": round(time.monotonic() - start, 3)}


def write_rows(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def markers(reference, primary, panel, output):
    """Create a core-side anchor and a cap-side marker for every curated end."""
    with output.open("w") as out:
        for locus in panel:
            chromosome, side = locus["id"].split(":")
            near_left = side == "5p"
            core = reference[chromosome]
            distance, width = locus["core_anchor"]
            if not near_left:
                distance = len(core) - distance - width
            sequence = core[distance : distance + width].upper()
            cap = primary[locus["cap"]].upper()
            strand = locus["cap_strand"]
            if strand == "-":
                cap = cap.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
            cap_lo, cap_hi = locus["cap_anchor"]
            if not near_left:
                cap_lo, cap_hi = len(cap) - cap_hi, len(cap) - cap_lo
            if not (0 <= distance and distance + width <= len(core) and 0 <= cap_lo < cap_hi <= len(cap)):
                raise ValueError(f"Out-of-bounds anchor at {locus['id']}")
            out.write(f">{locus['id']}:core\n{sequence}\n>{locus['id']}:cap\n{cap[cap_lo:cap_hi]}\n")


def load_marker_hits(paf):
    hits = defaultdict(list)
    with paf.open() as stream:
        for line in stream:
            hit = Hit.from_paf(line)
            if hit.mapq >= 20 and hit.identity >= 0.95 and (hit.end - hit.start) >= 0.8 * hit.qlength:
                hits[hit.read].append(hit)
    return hits


def rdna_from_agp(path):
    loci = defaultdict(set)
    with path.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            row = line.rstrip("\n").split("\t")
            if row[4] in {"N", "U"} and row[8] == "rna_tangle":
                loci[row[0]].add((int(row[1]) - 1, int(row[2])))
    return loci


def rdna_from_replay(path):
    loci = defaultdict(set)
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["gap_class"] == "rdna_array" and row["linkage_status"] == "flanking_connection_supported":
                loci[row["object"]].add((int(row["start"]), int(row["end"])))
    return loci


def score_assembly(panel, path, hits, arm, seconds, rdna, bridges):
    sequences = dict(read_fasta(path))
    rows = []
    for locus in panel:
        name = locus["id"]
        core = hits[name + ":core"]
        cap = hits[name + ":cap"]
        result, reason = "unresolved", "expected_cap_missing_or_separately_placed"
        target = ""
        gap_count = 0
        repeat_bp = 0
        independent_bridge = any(b["fold"] == "holdout" and b["independent_of_hifiasm"] for b in bridges[name])
        if len(core) == 1 and len(cap) == 1 and core[0].target == cap[0].target:
            a, b = core[0], cap[0]
            target = a.target
            left = name.endswith(":5p") == (a.strand == "+")
            order_ok = b.tend <= a.tstart if left else a.tend <= b.tstart
            tip_offset = b.tstart if left else b.tlength - b.tend
            if a.strand != b.strand or not order_ok:
                reason = "cap_alignment_has_incompatible_order_or_orientation"
                if independent_bridge:
                    result = "wrong_join"
            elif tip_offset > locus["cap_anchor"][1] + 2000:
                reason = "cap_marker_is_internal"
            else:
                gap_lo, gap_hi = (b.tend, a.tstart) if left else (a.tend, b.tstart)
                sequence = sequences[target].upper()
                gaps = {
                    (gap_lo + match.start(), gap_lo + match.end())
                    for match in re.finditer("N+", sequence[gap_lo:gap_hi])
                }
                gap_count = len(gaps)
                repeat_bp = terminal_repeats(sequence, "GCCTAA" if left else "TTAGGC", "5p" if left else "3p")
                if repeat_bp < 18:
                    reason = "expected_cap_present_without_a_terminal_tract"
                elif locus.get("control") == "rdna" and gaps and gaps <= rdna.get(target, set()):
                    result, reason = "known_linkage", "typed_rdna_gaps_array_sequence_and_order_unresolved"
                elif locus.get("control") == "shared_repeat" and not independent_bridge:
                    reason = "distal_assignment_lacks_discriminating_bridge"
                elif gaps:
                    reason = "expected_cap_present_across_sequence_gap"
                else:
                    result, reason = "candidate_closure", "oriented_cap_and_core_on_same_gapless_sequence"
        elif len(core) != 1 or len(cap) > 1:
            reason = "anchor_not_uniquely_placed"
        rows.append(
            {
                "arm": arm,
                "locus": name,
                "result": result,
                "reason": reason,
                "target": target,
                "terminal_repeat_bp": repeat_bp,
                "gap_runs": gap_count,
                "assembly_wall_seconds": seconds,
            }
        )
    return rows


def oriented_query(hit, direction):
    if hit.strand == direction:
        return "+", hit.start, hit.end
    return "-", hit.qlength - hit.end, hit.qlength - hit.start


def bridge_rows(panel, paf, graph, folds, eligible):
    """Find ordered, two-flank alignments on a single original ONT molecule."""
    windows = defaultdict(list)
    for locus in panel:
        if locus.get("bridge_graph") == graph:
            for side, anchor in enumerate(locus["bridge"]):
                unitig, _, lo, hi = anchor
                windows[unitig].append((locus["id"], side, lo, hi))
    candidates = defaultdict(lambda: ([], []))
    with paf.open() as stream:
        for line in stream:
            hit = Hit.from_paf(line)
            if hit.mapq < 20 or hit.identity < 0.80:
                continue
            for locus, side, lo, hi in windows[hit.target]:
                if min(hi, hit.tend) - max(lo, hit.tstart) >= 1000:
                    candidates[locus, hit.read][side].append(hit)
    rows = []
    loci = {entry["id"]: entry for entry in panel}
    for (name, read), (inward, distal) in sorted(candidates.items()):
        entry = loci[name]
        first, second = entry["bridge"]
        accepted = {}
        for a in inward:
            a_dir, a_start, a_end = oriented_query(a, first[1])
            for b in distal:
                b_dir, b_start, b_end = oriented_query(b, second[1])
                separation = b_start - a_end
                if (
                    a_dir == b_dir
                    and b_start - a_start >= 1000
                    and b_end - a_end >= 1000
                    and -3000 <= separation <= 30000
                ):
                    key = (a_dir, a_start, a_end, b_start, b_end)
                    accepted[key] = (a, b, separation)
        if len(accepted) != 1:
            continue
        a, b, separation = next(iter(accepted.values()))
        rows.append(
            {
                "locus": name,
                "molecule": read,
                "fold": folds[read],
                "graph": graph,
                "anchor_1": a.target,
                "anchor_2": b.target,
                "anchor_1_mapq": a.mapq,
                "anchor_2_mapq": b.mapq,
                "query_separation_bp": separation,
                "independent_of_hifiasm": eligible,
                "sequence_validation": "unmeasured",
            }
        )
    return rows


def verify_replay(files, output, minimap, steps):
    """Check the archived splice and patch replay independently of assembly scoring."""
    plan = json.loads(files["replay_plan"].read_text())
    if plan["fasta_sha256"] != sha256(files["reviewed_replay"]):
        raise ValueError("Reviewed replay FASTA digest disagrees with its assembly plan")
    parts = [
        (chromosome, part)
        for chromosome, record in plan["objects"].items()
        for part in record["parts"]
        if part.get("source") == "ont"
    ]
    selected = {part["record"] for _, part in parts}
    query = output / "replay_reads.fasta"
    with query.open("w") as out:
        for name, sequence in read_fasta(files["ont_subset"]):
            if name in selected:
                out.write(f">{name}\n{sequence}\n")
    paf = output / "replay_reads.paf"
    run([*minimap, "-x", "map-ont", "-c", str(files["reviewed_replay"]), str(query)], steps, "replay_read_check", paf)
    hits = defaultdict(list)
    with paf.open() as stream:
        for line in stream:
            hit = Hit.from_paf(line)
            if hit.mapq >= 20:
                hits[hit.read].append(hit)
    rows = []
    for chromosome, part in parts:
        supporting = [
            hit
            for hit in hits[part["record"]]
            if hit.target == chromosome
            and hit.strand == part["strand"]
            and hit.tstart <= part["start"] - 1000
            and hit.tend >= part["end"] + 1000
        ]
        rows.append(
            {
                "chromosome": chromosome,
                "start": part["start"],
                "end": part["end"],
                "source_molecule": part["record"],
                "inserted_bp": part["end"] - part["start"],
                "continuous_source_read": len(supporting) == 1,
                "validation": "replay_source_read_only",
                "sequence_accuracy": "unmeasured",
            }
        )
    if not any(row["continuous_source_read"] for row in rows):
        raise ValueError("No replay splice has the expected continuous two-flank source alignment")
    write_rows(output / "replay_splices.tsv", rows)
    patches = json.loads(files["replay_patches"].read_text())
    assembly = dict(read_fasta(files["reviewed_replay"]))
    patch_rows = []
    for patch in patches["patches"]:
        if patch["status"] != "applied":
            continue
        interval = patch["final_interval"]
        sequence = assembly[interval["record"]][interval["start"] : interval["end"]]
        if hashlib.sha256(sequence.upper().encode()).hexdigest() != patch["patch_sha256"]:
            raise ValueError(f"Approved HiFi replay patch digest mismatch: {patch['gap_id']}")
        patch_rows.append(
            {"gap_id": patch["gap_id"], **interval, "patch_bp": len(sequence), "approved_digest_verified": True}
        )
    if patch_rows:
        write_rows(output / "replay_patches.tsv", patch_rows)


def project_arms(files, panel, output, arms, assembly_times, bridges, minimap, steps):
    by_locus = defaultdict(list)
    for row in bridges:
        by_locus[row["locus"]].append(row)

    query = output / "markers.fasta"
    markers(dict(read_fasta(files["reference"])), dict(read_fasta(output / "primary.fasta")), panel, query)
    rows = []
    for arm, arm_fasta in arms.items():
        paf = output / f"{arm}.markers.paf"
        run([*minimap, "-x", "asm5", "-c", str(arm_fasta), str(query)], steps, f"project_{arm}", paf)
        rdna = {}
        if arm == "reviewed_replay":
            rdna = rdna_from_replay(files["replay_gaps"])
        elif arm != "hifiasm":
            rdna = rdna_from_agp(output / arm / "scaffolds.agp")
        rows.extend(score_assembly(panel, arm_fasta, load_marker_hits(paf), arm, assembly_times[arm], rdna, by_locus))

    for row in rows:
        evidence = by_locus[row["locus"]]
        row["discovery_ont_molecules"] = sum(hit["fold"] == "discovery" for hit in evidence)
        row["held_out_ont_molecules"] = sum(hit["fold"] == "holdout" for hit in evidence)
        row["validation_status"] = "unknown"
        if row["result"] == "wrong_join":
            row["validation_status"] = "independent_linkage_conflict"
        elif row["result"] == "known_linkage":
            row["validation_status"] = "curated_rdna_control"
        elif row["result"] == "candidate_closure" and any(
            hit["fold"] == "holdout" and hit["independent_of_hifiasm"] for hit in evidence
        ):
            row["validation_status"] = "independent_linkage_support"
        if row["arm"] != "graph_with_ont":
            continue
        if row["result"] == "unresolved" and row["discovery_ont_molecules"]:
            row["reason"] += ";bounded_read_candidate_available"
    write_rows(output / "loci.tsv", rows)
    summary = []
    for arm in arms:
        group = [row for row in rows if row["arm"] == arm]
        outcomes = Counter(row["result"] for row in group)
        independently_supported = sum(row["validation_status"] == "independent_linkage_support" for row in group)
        summary.append(
            {
                "arm": arm,
                "loci": len(group),
                "candidate_closures": outcomes["candidate_closure"],
                "independently_supported_closures": independently_supported,
                "candidate_closures_without_independent_validation": outcomes["candidate_closure"]
                - independently_supported,
                "known_rdna_linkages": outcomes["known_linkage"],
                "unresolved": outcomes["unresolved"],
                "confirmed_wrong_joins": outcomes["wrong_join"],
                "assembly_wall_seconds": assembly_times[arm],
            }
        )
    write_rows(output / "summary.tsv", summary)


def build_report(inputs_path, panel_path, output):
    manifest = json.loads(inputs_path.read_text())
    panel = json.loads(panel_path.read_text())
    output.mkdir(parents=True, exist_ok=False)
    files = {name: Path(path).resolve(strict=True) for name, path in manifest["files"].items()}
    steps = {}
    assembly_times = {
        "hifiasm": manifest["archived_wall_seconds"]["hifiasm"],
        "reviewed_replay": manifest["archived_wall_seconds"]["reviewed_replay"],
    }

    for graph in ("primary", "raw"):
        extract_gfa(files[graph], output / f"{graph}.fasta")
    ont_ids = split_reads(files["ont_subset"], output)
    with (output / "read_folds.tsv").open() as stream:
        folds = {row["molecule"]: row["fold"] for row in csv.DictReader(stream, delimiter="\t")}
    if set(folds) != ont_ids:
        raise ValueError("ONT partition is inconsistent")

    minimap = ["minimap2", "-t", str(manifest["threads"])]
    bridges = []
    for graph in ("primary", "raw"):
        paf = output / f"ont_to_{graph}.paf"
        run(
            [*minimap, "-x", "map-ont", "-c", str(output / f"{graph}.fasta"), str(files["ont_subset"])],
            steps,
            f"ont_to_{graph}",
            paf,
        )
        bridges.extend(bridge_rows(panel, paf, graph, folds, manifest["ont_independent_of_hifiasm"]))
    if bridges:
        write_rows(output / "read_bridges.tsv", bridges)

    discovery_paf = output / "discovery.paf"
    with (output / "ont_to_primary.paf").open() as source, discovery_paf.open("w") as dest:
        for line in source:
            if folds[line.split("\t", 1)[0]] == "discovery":
                dest.write(line)

    finish = [
        "gfapdefinisher",
        "finish",
        "--gfa",
        str(files["primary"]),
        "--tiara",
        str(files["tiara"]),
        "--barrnap",
        str(files["barrnap"]),
        "--end-evidence",
        str(files["phased_ends"]),
        "--nominate-super",
    ]
    arms = {"hifiasm": files["hifiasm"]}
    for arm in ("graph", "graph_with_ont"):
        extra = ["--ont-paf", str(discovery_paf), "--ont-reads", str(output / "discovery.fasta")]
        run([*finish, "--out-dir", str(output / arm), *(extra if arm == "graph_with_ont" else [])], steps, arm)
        assembly_times[arm] = steps[arm]["wall_seconds"]
        arms[arm] = output / arm / "scaffolds.fasta"
    arms["reviewed_replay"] = files["reviewed_replay"]

    project_arms(files, panel, output, arms, assembly_times, bridges, minimap, steps)

    verify_replay(files, output, minimap, steps)

    report = {
        "inputs": manifest,
        "files": {name: sha256(path) for name, path in files.items()},
        "arm_sha256": {name: sha256(path) for name, path in arms.items()},
        "panel_sha256": sha256(panel_path),
        "script_sha256": sha256(Path(__file__)),
        "steps": steps,
        "minimap2_version": subprocess.check_output(["minimap2", "--version"], text=True).strip(),
    }
    (output / "manifest.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--panel", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    build_report(args.inputs, args.panel, args.output.resolve())


if __name__ == "__main__":
    main()
