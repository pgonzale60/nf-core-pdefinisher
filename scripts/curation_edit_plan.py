"""Normalize graph and BAM observations into a reference-bound curation decision plan."""

import csv
import hashlib
import json

from approved_hifi_patches import reverse_complement
from package_reviewed_assembly import read_fasta, sha256

MIN_ANCHOR_BP = 30
GRAPH_SOURCES = {"primary", "raw"}


def interval(lengths, record, start, end, side=None):
    if record not in lengths:
        return None
    if start in (None, "") or end in (None, ""):
        if side not in ("5p", "3p"):
            return None
        start = end = 0 if side == "5p" else lengths[record]
    start, end = int(start), int(end)
    if not 0 <= start <= end <= lengths[record]:
        raise ValueError(f"Edit interval {record}:{start}-{end} is outside the curated reference")
    location = {"record": record, "start": start, "end": end}
    if side in ("5p", "3p"):
        location["side"] = side
    return location


def read_proposals(lengths, artifacts):
    files = {suffix: path for path in artifacts for suffix in (
        "curation_manifest.json", "patches_manifest.tsv", "walker_manifest.tsv", "rdna_manifest.tsv", "trans_manifest.tsv"
    ) if path.name.endswith(suffix)}
    if not artifacts:
        return []
    if len(files) != len(artifacts) or "curation_manifest.json" not in files:
        raise ValueError("Expected one blueprint and distinct BAM resolver manifests")
    blueprint = json.loads(files.pop("curation_manifest.json").read_text())
    cards = {}
    proposals = []
    for key in ("action_cards", "curation_cards", "telomere_cards"):
        for entry in blueprint.get(key, []):
            card_id = entry["card_id"]
            if card_id in cards:
                continue
            cards[card_id] = entry
            span = card_interval(lengths, entry)
            proposals.append(proposal("bam", f"blueprint:{card_id}", entry.get("action", "unclassified"),
                                      [span] if span else [], {"card_id": card_id, "observations": entry.get("evidence", {})}))
    for suffix, path in sorted(files.items()):
        with path.open() as handle:
            for index, row in enumerate(csv.DictReader(handle, delimiter="\t"), 1):
                card_id = row.get("card_id", row.get("gap_id", ""))
                if suffix == "walker_manifest.tsv":
                    targets = [interval(lengths, row["chrom"], None, None, row["terminus"])]
                elif suffix == "patches_manifest.tsv":
                    targets = [interval(lengths, row["chrom"], row["gap_start"], row["gap_end"])]
                elif suffix == "trans_manifest.tsv":
                    targets = transfer_intervals(lengths, row)
                else:
                    targets = [card_interval(lengths, cards.get(card_id, {}))]
                observations = {key: value for key, value in row.items() if key and not key.endswith("_fasta")}
                proposals.append(proposal("bam", f"{suffix}:{index}", row.get("outcome") or row.get("status", "unclassified"),
                                          [target for target in targets if target],
                                          {"manifest": path.name, "card_id": card_id, "observations": observations}))
    return proposals


def card_interval(lengths, card):
    start = card.get("start") if card.get("start") is not None else card.get("start_pos")
    end = card.get("end") if card.get("end") is not None else card.get("end_pos")
    return interval(lengths, card.get("chrom"), start, end, card.get("terminus"))


def transfer_intervals(lengths, row):
    sources = [interval(lengths, row["source_chrom"], row.get(f"{prefix}_start"), row.get(f"{prefix}_end"))
               for prefix in ("source_gap", "contig")]
    source = [span for span in sources if span]
    if len(source) == 2:
        source = [interval(lengths, row["source_chrom"], min(s["start"] for s in source), max(s["end"] for s in source))]
    target = row.get("target_chrom")
    if target not in lengths or not row.get("target_coord"):
        return source
    site = int(row["target_coord"])
    feature = row.get("target_feature")
    if site <= 10000 or feature == "5_prime_terminus":
        source.append(interval(lengths, target, None, None, "5p"))
    elif abs(site - lengths[target]) <= 10000 or feature == "3_prime_terminus":
        source.append(interval(lengths, target, None, None, "3p"))
    else:
        source.append(interval(lengths, target, site, site))
    return source


def proposal(source, identifier, kind, targets, evidence):
    return {"id": f"{source}:{identifier}", "source": source, "kind": kind, "targets": targets, "evidence": evidence}


def catalog_candidates(row):
    """Tie the catalog's positional evidence columns to their candidate ports."""
    endings = row["candidate_endings"].split(";") if row["candidate_endings"] else []
    groups = []
    for name in ("candidate_families", "candidate_molecules"):
        cells = row[name].split(";") if row.get(name) else [""] * len(endings)
        if len(cells) != len(endings):
            raise ValueError(f"{row['end_id']}: {name} does not match the candidate ends")
        groups.append(cells)
    candidates = []
    for ending, families, molecules in zip(endings, *groups, strict=True):
        port, _, tags = ending.partition("[")
        candidates.append({
            "port": port,
            "evidence_tags": list(filter(None, tags.removesuffix("]").split(","))),
            "family_ids": families.split(",") if families else [],
            "reported_molecule_ids": molecules.split(",") if molecules else [],
        })
    return candidates


def graph_proposals(lengths, candidate_rows):
    proposals = []
    for row in candidate_rows:
        locations = {}
        alignments = []
        for hit in filter(None, row["curated_end_candidates"].split(";")):
            record, side, strand, ref_dist, graph_dist, mapq = hit.rsplit(":", 5)
            location = interval(lengths, record, None, None, side)
            if location:
                locations[record, side] = location
                alignments.append({"record": record, "side": side, "strand": strand, "mapq": int(mapq),
                                   "reference_tip_distance": int(ref_dist), "graph_tip_distance": int(graph_dist)})
        proposals.append(proposal("graph", row["end_id"], "graph_end_candidate", list(locations.values()), {
            "graph_category": row["category"], "horizon_port": row["horizon_port"],
            "competing_graph_ends": row["candidate_endings"], "family_unitig_matches": row["family_unitig_matches"],
            "candidate_ends": catalog_candidates(row),
            "certain_ports": row.get("certain_ports", ""), "certain_joins": row.get("certain_joins", ""),
            "reference_alignments": alignments,
            "reference_alignment_spans": json.loads(row.get("curated_end_alignment_spans") or "[]"),
        }))
    return proposals


def overlaps(left, right):
    if left["record"] != right["record"]:
        return False
    if left["start"] == left["end"] or right["start"] == right["end"]:
        return left["start"] <= right["end"] and right["start"] <= left["end"]
    return left["start"] < right["end"] and right["start"] < left["end"]


def review_reason(candidate):
    if candidate["source"] == "graph":
        if len(candidate["targets"]) > 1:
            return "competing_curated_end_placements"
        category = candidate["evidence"]["graph_category"]
        if category == "shared":
            return "shared_terminal_repeat"
        if category in ("bounded", "open"):
            return "germline_linkage_unresolved"
        return "reference_splice_not_validated"
    return "bam_edit_requires_review"


def read_closure_approvals(path, reference_digest, graph_digest, recipe_digest):
    """Load per-locus closure approvals bound to the reference, primary graph, and reviewed recipe."""
    document = json.loads(path.read_text())
    expected = {"reference_sha256": reference_digest, "graph_sha256": graph_digest, "recipe_sha256": recipe_digest}
    if document.get("version") != 1 or any(document.get(key) != value for key, value in expected.items()):
        raise ValueError("Graph closure approvals do not match the curated reference, primary graph, "
                         "reviewed recipe, or approval format")
    approvals, loci = {}, set()
    for entry in document["closures"]:
        end_id = entry.get("end_id")
        anchor = entry.get("inward_anchor")
        if (entry.get("side") not in ("5p", "3p") or entry.get("strand") not in ("+", "-")
                or not all(entry.get(key) for key in ("record", "port"))
                or not isinstance(anchor, dict) or not isinstance(anchor.get("bp"), int)
                or not isinstance(anchor.get("sha256"), str)):
            raise ValueError(f"Malformed graph closure approval: {end_id!r}")
        locus = closure_end(entry)
        if not end_id or end_id in approvals or locus in loci:
            raise ValueError(f"Invalid or repeated graph closure approval: {end_id!r} at {locus}")
        loci.add(locus)
        approvals[end_id] = entry
    return approvals


def occurrences(sequence, query):
    positions, pos = [], sequence.find(query)
    while pos >= 0:
        positions.append(pos)
        pos = sequence.find(query, pos + 1)
    return positions


def terminal_port(layout, record, side):
    """Source port in the direction outward from the reviewed chromosome."""
    obj = layout["objects"].get(record, {})
    parts = obj.get("parts", [])
    end = (parts[0] if side == "5p" else parts[-1]) if parts else {}
    if end.get("source") not in GRAPH_SOURCES:
        # A finish-scaffold slice ends in the graph unitig its recipe assigns as the cap.
        end = obj.get("caps", {}).get(side, {})
    if "record" not in end:
        return None
    strand = end.get("strand", "+")
    outward = strand if side == "3p" else ("-" if strand == "+" else "+")
    return end["record"] + outward


def scaffold_continuous(evidence, port, layout, record, side):
    """A resolved end needs no join: the finish path already reaches the telomeric port placed at this end."""
    return (evidence["graph_category"] == "resolved"
            and port == evidence["horizon_port"] == terminal_port(layout, record, side))


def closure_veto(entry, candidate, typed_end, typed_candidates, layout):
    """Require distinct spanning molecules from the graph tool's typed evidence, unless the end needs no join."""
    evidence = candidate["evidence"]
    record, side = entry["record"], entry["side"]
    if not any((a["record"], a["side"], a["strand"]) == (record, side, entry["strand"]) and a["mapq"] >= 20
               for a in evidence["reference_alignments"]):
        return "end_or_orientation_not_among_reference_alignments"
    if typed_end is None:
        return None if scaffold_continuous(evidence, entry["port"], layout, record, side) else "typed_graph_evidence_required"
    chosen = next((c for c in typed_end["candidates"] if c["distal_port"] == entry["port"]), None)
    if chosen is None:
        return "approved_port_not_a_candidate"
    if any(tag.startswith("partial") for tag in chosen["legacy_evidence"]):
        return "partial_walk_cannot_approve_join"
    aligned = spanning_ids(chosen)
    if not aligned:
        return "no_molecule_spans_proposed_join"
    molecules = set(entry.get("molecule_ids", []))
    if not molecules or not molecules <= aligned:
        return "approved_molecules_do_not_span_join"
    competitors = set().union(*(spanning_ids(typed_candidates[cid]) for cid in chosen["competing_candidate_ids"]))
    if chosen["status"] not in ("unique", "preferred") or not molecules - competitors:
        return "approved_molecules_do_not_distinguish_port"
    if terminal_port(layout, record, side) != chosen["distal_port"]:
        return "approved_port_not_at_accepted_chromosome_end"
    return None


def spanning_ids(candidate):
    return {m["molecule_id"] for m in candidate["spanning"]["junction_molecules"] if m["flanks"]}


def closure_splice(entry, reference_records, reviewed_records):
    """Locate the same inward, forward-reference anchor in both assemblies."""
    record, side = closure_end(entry)
    reference = reference_records[record].upper()
    anchor = entry["inward_anchor"]
    bp = anchor["bp"]
    start = anchor.get("start", 0 if side == "5p" else len(reference) - bp)
    if type(start) is not int or not (MIN_ANCHOR_BP <= bp and 0 <= start <= len(reference) - bp):
        return None, "inward_anchor_length_or_coordinate_invalid"
    forward = reference[start:start + bp]
    outer = forward if side == "5p" else reverse_complement(forward)
    if "N" in outer or entry["inward_anchor"]["sha256"] != sha256_text(outer):
        return None, "inward_anchor_differs_from_reference"
    if len(occurrences(reference, forward)) != 1:
        return None, "inward_anchor_not_unique_in_curated_chromosome"
    final = reviewed_records.get(record, "").upper()
    hits = occurrences(final, forward)
    if len(hits) != 1:
        return None, "inward_anchor_not_unique_in_accepted_assembly"
    if side == "5p":
        reference_interval, reviewed_interval = [0, start], [0, hits[0]]
    else:
        reference_interval = [start + bp, len(reference)]
        reviewed_interval = [hits[0] + bp, len(final)]
    a, b = reference_interval
    c, d = reviewed_interval
    if c == d or reference[a:b] == final[c:d]:
        return None, "closure_absent_from_accepted_assembly"
    return {"reference": reference_interval, "reviewed": reviewed_interval,
            "inward_anchor": [start, start + bp]}, "approved_closure_anchor_located"


def closure_end(entry):
    return entry["record"], entry["side"]


def sha256_text(text):
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def approve_closures(approvals, candidates, reference_records, reviewed_records, layout, typed_ends, chromosomes):
    """Judge each approval against its graph proposal; return per-proposal outcomes and an audit list."""
    by_end = {c["id"]: c for c in candidates if c["source"] == "graph" and c["kind"] == "graph_end_candidate"}
    typed_candidates = {c["candidate_id"]: c for end in typed_ends.values() for c in end["candidates"]}
    outcomes, audit = {}, []
    for end_id, entry in sorted(approvals.items()):
        candidate = by_end.get(f"graph:{end_id}")
        splice = None
        if entry["record"] not in chromosomes:
            reason = "target_is_not_a_curated_chromosome"
        elif candidate is None:
            reason = "unknown_graph_end"
        else:
            reason = closure_veto(entry, candidate, typed_ends.get(end_id), typed_candidates, layout)
        if reason is None:
            splice, reason = closure_splice(entry, reference_records, reviewed_records)
        if splice:
            start, end = splice["inward_anchor"]
            if not any((a["record"], a["side"], a["strand"]) == (*closure_end(entry), entry["strand"])
                       and a["mapq"] >= 20 and a["start"] <= start < end <= a["end"]
                       for a in candidate["evidence"]["reference_alignment_spans"]):
                splice, reason = None, "inward_anchor_outside_curated_alignment"
        state = "accepted" if splice else "withheld"
        result = {"end_id": end_id, "record": entry["record"], "side": entry["side"], "port": entry["port"],
                  "status": state, "reason": reason}
        if candidate is not None:
            outcomes[candidate["id"]] = (state, reason, entry)
        if splice:
            result["splice"] = splice
        audit.append(result)
    return outcomes, audit


def decide(reference, graph_rows, bam_artifacts, reviewed, reviewed_recipe, output, nuclear_chromosomes=None,
           closure_approvals=None, graph_sha256=None, closure_layout=None, typed_ends=None):
    """Choose the reference or an explicit replay and record every candidate's disposition."""
    reference_records = dict(read_fasta(reference))
    lengths = {name: len(seq) for name, seq in reference_records.items()}
    reference_digest = sha256(reference)
    candidates = graph_proposals(lengths, graph_rows) + read_proposals(lengths, bam_artifacts)
    accepted = None
    selected = reference
    if reviewed:
        recipe = json.loads(reviewed_recipe.read_text())
        if recipe.get("reference_sha256", reference_digest) != reference_digest:
            raise ValueError("Reviewed recipe describes a different curated reference")
        reviewed_digest = sha256(reviewed)
        if reviewed_digest != recipe.get("expected_sha256"):
            raise ValueError("Reviewed replay requires a matching expected FASTA checksum")
        reviewed_records = dict(read_fasta(reviewed))
        required_records = lengths.keys() if nuclear_chromosomes is None else nuclear_chromosomes
        # With closure approvals the recipe only supplies approved terminal slices; the reference stays the base.
        if not closure_approvals and (missing := sorted(required_records - reviewed_records.keys())):
            raise ValueError(f"Reviewed replay omits curated records: {', '.join(missing)}")
        changed = [interval(lengths, record, 0, lengths[record]) for record in sorted(lengths.keys() & reviewed_records.keys())
                   if reviewed_records[record].upper() != reference_records[record].upper()]
        accepted = proposal("graph", "reviewed_replay", "reviewed_assembly", changed, {
            "recipe_sha256": sha256(reviewed_recipe), "fasta_sha256": reviewed_digest,
            "added_records": sorted(reviewed_records.keys() - lengths.keys()),
            "preserved_reference_records": sorted(lengths.keys() - reviewed_records.keys()),
        })
        candidates.append(accepted)
        selected = reviewed

    outcomes, audit = {}, []
    if closure_approvals:
        if not reviewed or closure_layout is None:
            raise ValueError("Graph closure approvals require a reviewed recipe and its layout")
        approvals = read_closure_approvals(closure_approvals, reference_digest, graph_sha256, sha256(reviewed_recipe))
        outcomes, audit = approve_closures(approvals, candidates, reference_records, reviewed_records,
                                           json.loads(closure_layout.read_text()), typed_ends or {}, required_records)
    closed = {row["end_id"]: interval(lengths, row["record"], *row["splice"]["reference"], row["side"])
              for row in audit if row["status"] == "accepted"}
    decisions = []
    for candidate in sorted(candidates, key=lambda item: item["id"]):
        if candidate["id"] in outcomes:
            state, reason, entry = outcomes[candidate["id"]]
            targets = [closed[entry["end_id"]]] if state == "accepted" else candidate["targets"]
            candidate = {**candidate, "targets": targets,
                         "approval": {key: entry[key] for key in ("record", "side", "strand", "port", "inward_anchor",
                                                                 "molecule_ids") if key in entry}}
        elif candidate["source"] == "bam" and any(overlaps(a, b) for a in candidate["targets"] for b in closed.values()):
            state, reason = "superseded", "superseded_by_approved_graph_closure"
        elif candidate is accepted:
            state, reason = (("review_required", "recipe_used_as_approved_end_source") if closure_approvals
                             else ("accepted", "checksum_verified_reviewed_recipe"))
        elif not candidate["targets"]:
            state, reason = "unplaced", "no_curated_reference_interval"
        elif accepted and any(overlaps(a, b) for a in candidate["targets"] for b in accepted["targets"]):
            state, reason = "review_required", "within_reviewed_replay_scope"
        else:
            state, reason = "review_required", review_reason(candidate)
        decisions.append({**candidate, "decision": state, "reason": reason})
    output.write_text(json.dumps({
        "version": 1, "coordinate_system": "curated FASTA, zero-based half-open",
        "reference_sha256": reference_digest, "delivery_sha256": sha256(selected) if accepted else reference_digest,
        "accepted_proposal": accepted["id"] if accepted and not closure_approvals else None,
        "graph_closure_approvals": audit, "proposals": decisions,
    }, sort_keys=True, indent=2) + "\n")
    return selected
