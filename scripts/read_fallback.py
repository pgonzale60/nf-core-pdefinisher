"""Fill chromosome ends and rDNA gaps the graph route left open with the BAM resolvers' sequences.

Each end and gap has one source, in order of confidence: an accepted graph closure, then one
read-based fallback, then the reference. A fallback is judged on the sequence it would deliver.
It is withheld if the retained tip is already telomeric, if a capping fill leaves the tip
open, or if its non-telomeric k-mers already occur on the same arm (graph-sourced sequence,
nearby retained sequence or an earlier fill). The resolver coordinates and payloads follow
pde_generate_agp.py, which applies the same manifests on the BAM-only route.
"""

import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

from approved_hifi_patches import reference_layout, reverse_complement
from auto_approve import telomeric
from final_assessment import MITOCHONDRIAL_IDS
from package_reviewed_assembly import append_layout_slice, assembly_intervals, read_fasta, sha256

DNA = re.compile(r"[ACGTN]+")
EXCISIONS = ("EXCISE_DUMMY_GAP", "EXCISE_GAP", "PRUNE_CHIMERIC_TERMINUS")
NO_FILL = ("EXTENDED_SUBTELOMERE_ONLY", "ALREADY_CAPPED")
CAPPED_RDNA = ("CASSETTE_RESOLVED_CAPPED", "CASSETTE_RESOLVED_ENTITY_CAPPED")
SATELLITE = "RESOLVED_BY_SATELLITE_SCAFFOLD"
FALLBACK_SOURCES = ("telomere_walker", "rdna_cassette")
NON_GRAPH_SOURCES = ("reference", "hifi_gap_patch", *FALLBACK_SOURCES)


def number(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def manifest_rows(manifests, suffix):
    path = next((p for p in manifests if p.name.endswith(suffix)), None)
    if path is None:
        return []
    with path.open() as handle:
        return [(f"bam:{suffix}:{index}", row) for index, row in enumerate(csv.DictReader(handle, delimiter="\t"), 1)]


def blueprint_cards(manifests):
    path = next((p for p in manifests if p.name.endswith("curation_manifest.json")), None)
    if path is None:
        return []
    data = json.loads(path.read_text())
    cards = [card for key in ("action_cards", "curation_cards", "telomere_cards") for card in data.get(key, [])]
    for group in (data.get("domains") or {}).values():
        if isinstance(group, list):
            cards += group
    return cards


def terminal_excisions(cards, lengths):
    """The ends the walker attached its extensions to, past terminal excisions (pde_telomere_walker)."""
    five, three = {}, {}
    for card in cards:
        record = card.get("chrom", "")
        if record not in lengths:
            continue
        length = lengths[record]
        start, end = number(card.get("start", card.get("start_pos"))), number(card.get("end", card.get("end_pos")))
        if card.get("action") in EXCISIONS:
            if start == 0 and end > 0:
                five[record] = max(five.get(record, 0), end)
            if end >= length > start:
                three[record] = min(three.get(record, length), start)
        if "effective_chrom_start" in card:
            five[record] = max(five.get(record, 0), number(card["effective_chrom_start"]))
        if number(card.get("effective_chrom_len")) > 0:
            three[record] = min(three.get(record, length), number(card["effective_chrom_len"]))
    return five, three


def payload(directory, path):
    if directory is None or not path or path == "NONE":
        return ""
    candidate = Path(directory) / Path(path).name
    records = list(read_fasta(candidate)) if candidate.is_file() else []
    sequence = records[0][1].upper() if len(records) == 1 else ""
    return sequence if DNA.fullmatch(sequence) and sequence.strip("N") else ""


def candidates(manifests, walker_dir, rdna_dir, lengths, chromosomes):
    """Every walker extension and passing rDNA cassette as a fill of a reference interval."""
    cards = blueprint_cards(manifests)
    by_card = {card["card_id"]: card for card in cards if card.get("card_id")}
    five, three = terminal_excisions(cards, lengths)
    found = []
    for identifier, row in manifest_rows(manifests, "walker_manifest.tsv"):
        record, side, status = row.get("chrom", ""), row.get("terminus", ""), row.get("status", "")
        if record not in chromosomes or record not in lengths or side not in ("5p", "3p"):
            continue
        fill = {"id": identifier, "source": "telomere_walker", "record": record, "side": side, "kind": status}
        sequence = payload(walker_dir, row.get("extension_fasta"))
        if status in NO_FILL or number(row.get("added_bp")) <= 0:
            fill.update(status="abstained", reason="no_fill_proposed")
        elif not sequence:
            fill.update(status="withheld", reason="invalid_or_missing_payload")
        else:
            start, end = (0, five.get(record, 0)) if side == "5p" else (three.get(record, lengths[record]), lengths[record])
            fill.update(start=start, end=end, sequence=sequence, signature=sequence, caps=True, priority=1,
                        gap="satellite_port" if status == SATELLITE else "unknown")
        found.append(fill)
    for identifier, row in manifest_rows(manifests, "rdna_manifest.tsv"):
        card = by_card.get(row.get("card_id"), {})
        record = row.get("chrom") or card.get("chrom", "")
        if record not in chromosomes or record not in lengths:
            continue
        side = card.get("terminus") if card.get("terminus") in ("5p", "3p") else None
        fill = {"id": identifier, "source": "rdna_cassette", "record": record, "side": side, "kind": row.get("status", "")}
        sequence = payload(rdna_dir, row.get("cassette_fasta"))
        start, end = number(card.get("start", card.get("start_pos"))), number(card.get("end", card.get("end_pos")))
        if row.get("gatekeeper_result") != "PASS":
            fill.update(status="abstained", reason="resolver_gatekeeper_failed")
        elif not sequence:
            fill.update(status="withheld", reason="invalid_or_missing_payload")
        elif not card or not 0 <= start <= end <= lengths[record]:
            fill.update(status="withheld", reason="no_reference_interval_for_card")
        else:
            anchor, monomer = number(row.get("core_anchor_len")), number(row.get("monomer_len"))
            capped = row.get("status") in CAPPED_RDNA or row.get("distal_telo_status") == "TELO_CAPPED"
            if side == "5p":
                start = 0
            elif side == "3p":
                end = lengths[record]
            fill.update(start=start, end=end, signature=sequence[anchor:anchor + monomer] or sequence,
                        sequence=reverse_complement(sequence) if side == "5p" else sequence,
                        caps=bool(side) and capped, priority=0 if capped else 2, gap="rdna")
        found.append(fill)
    return found


def kmers(sequence, k):
    found = set()
    for i in range(len(sequence) - k + 1):
        word = sequence[i:i + k]
        if "N" not in word:
            found.add(min(word, reverse_complement(word)))
    return found


def place(fill, reference, target, closed_ends, closed_spans, guard, flank):
    """Locate the fill's reference interval in the delivered record, or say why it cannot be used."""
    record, side, start, end = fill["record"], fill["side"], fill["start"], fill["end"]
    if side and (record, side) in closed_ends:
        return None, "superseded", "superseded_by_graph_closure"
    if not side and any(a < end and start < b for a, b in closed_spans.get(record, ())):
        return None, "superseded", "superseded_by_graph_closure"
    if side == "5p":
        keep = min(len(reference), end + guard)
        return ((0, end), None, None) if target[:keep] == reference[:keep] else (
            None, "withheld", "end_changed_by_another_source")
    if side == "3p":
        keep = min(len(reference), len(reference) - start + guard)
        if keep > len(target) or target[len(target) - keep:] != reference[len(reference) - keep:]:
            return None, "withheld", "end_changed_by_another_source"
        return (len(target) - (len(reference) - start), len(target)), None, None
    left = reference[max(0, start - flank):start]
    probe = left + reference[start:end] + reference[end:end + flank]
    at = target.find(probe)
    if at < 0:
        return None, "withheld", "interval_changed_by_another_source"
    if target.find(probe, at + 1) >= 0:
        return None, "withheld", "flanks_not_unique"
    return (at + len(left), at + len(left) + end - start), None, None


def measure(fill, placement, target, graph_spans, earlier, motif, policy):
    """Share of the fill's non-telomeric k-mers already present nearby, and where on the record they sit."""
    settings = policy["fallback"]
    a, b = placement
    k, reach = settings["kmer"], settings["neighbourhood_bp"]
    telomere = kmers(motif * (k // len(motif) + 2), k)
    signature = kmers(fill["signature"], k) - telomere
    sources = [("arm_before", max(0, a - reach), target[max(0, a - reach):a]), ("arm_after", b, target[b:b + reach])]
    sources += [("graph_sequence", start, text) for start, text in graph_spans]
    sources += [("earlier_fallback", x, sequence) for (x, y), sequence in earlier if x < b + reach and a - reach < y]
    shared, regions = set(), []
    for label, offset, text in sources:
        hits, first, last = set(), None, None
        for i in range(len(text) - k + 1):
            word = text[i:i + k]
            if "N" not in word and (key := min(word, reverse_complement(word))) in signature:
                hits.add(key)
                first = offset + i if first is None else first
                last = offset + i + k
        if hits:
            regions.append({"source": label, "start": first, "end": last, "shared_kmers": len(hits)})
        shared |= hits
    return {"signature_kmers": len(signature), "shared_kmers": len(shared),
            "shared_kmer_fraction": round(len(shared) / len(signature), 4) if signature else 0.0,
            "shared_regions": regions}


def judge(fill, placement, target, overlap, motif, policy):
    a, b = placement
    side = fill["side"]
    if side and telomeric(target[b:] if side == "5p" else target[:a], motif, side, policy):
        return "telomere_already_present"
    if fill["caps"] and not telomeric(fill["sequence"] + target[b:] if side == "5p" else target[:a] + fill["sequence"],
                                      motif, side, policy):
        return "fallback_tip_not_telomeric"
    if overlap["shared_kmer_fraction"] >= policy["fallback"]["max_shared_kmer_fraction"]:
        return "rdna_already_present_on_arm" if fill["source"] == "rdna_cassette" else "sequence_already_present_on_arm"
    return None


def merged(intervals):
    out = []
    for a, b in sorted(intervals):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def overlap_bp(left, right):
    return sum(max(0, min(b, d) - max(a, c)) for a, b in left for c, d in right)


def placed_records(base_records, chromosomes, sequences, fill_ids, policy, work, threads):
    """Unplaced records that an applied walker or patch fill already carries, each on its own fill interval.

    A record counts as placed when blocks of at least `placed_record_identity` cover `placed_record_fraction` of
    it. Records are assigned longest first and a record is placed only if the fill interval it covers overlaps the
    intervals already claimed by placed records by at most `placed_record_overlap` of its length, so repeats that
    a single fill copy covers are not all removed. Chromosomes and mitochondrial records are never placed this
    way, and rDNA cassettes (representative unit arrays, not loci) are not offered in `fill_ids`.
    """
    settings = policy["fallback"]
    unplaced = {name: seq for name, seq in base_records.items()
                if name not in chromosomes and name.casefold() not in MITOCHONDRIAL_IDS}
    if not unplaced or not fill_ids:
        return {}
    query = work / "unplaced_records.fa"
    query.write_text("".join(f">{name}\n{seq}\n" for name, seq in unplaced.items()))
    paf = work / "unplaced_to_fills.paf"
    with paf.open("w") as handle:
        subprocess.run(["minimap2", "-c", "-x", "asm5", "-t", str(threads), str(sequences), str(query)],
                       stdout=handle, stderr=subprocess.DEVNULL, check=True)
    blocks = {}
    for line in paf.read_text().splitlines():
        row = line.split("\t")
        if row[5] in fill_ids and int(row[9]) >= settings["placed_record_identity"] * int(row[10]):
            query_span, fill_span = blocks.setdefault((row[0], row[5]), ([], []))
            query_span.append((int(row[2]), int(row[3])))
            fill_span.append((int(row[7]), int(row[8])))
    candidates = {}
    for (name, fill_id), (query_span, fill_span) in blocks.items():
        coverage = sum(b - a for a, b in merged(query_span)) / len(unplaced[name])
        if coverage >= settings["placed_record_fraction"] and coverage > candidates.get(name, {}).get("coverage", 0):
            candidates[name] = {"record": name, "length": len(unplaced[name]), "coverage": round(coverage, 4),
                                "fill": fill_id, "fill_intervals": merged(fill_span)}
    claimed, placed = {}, {}
    for name in sorted(candidates, key=lambda n: (-len(unplaced[n]), n)):
        entry = candidates[name]
        taken = claimed.setdefault(entry["fill"], [])
        if overlap_bp(entry["fill_intervals"], taken) <= settings["placed_record_overlap"] * entry["length"]:
            taken.extend(map(tuple, entry["fill_intervals"]))
            taken[:] = map(tuple, merged(taken))
            placed[name] = entry
    return placed


def junction(fill, arm, hit, anchor_bp=40, reach=2000, slack=300):
    """First exact `anchor_bp` match inside the overlap hit: fill[:i] + arm[j:] is then seamless."""
    q0, t0 = hit["q0"], hit["t0"]
    for i in range(q0, min(hit["q1"] - anchor_bp, q0 + reach)):
        word = fill[i:i + anchor_bp]
        if "N" in word:
            continue
        guess = t0 + i - q0
        lo = max(0, guess - slack)
        j = arm.find(word, lo, guess + slack + anchor_bp)
        if j >= 0 and arm.find(word, j + 1, guess + slack + anchor_bp) < 0:
            return i, j
    return None


def trim_fill(fill, placement, target, settings, motif, policy, work, threads):
    """Join a withheld fill to the arm at the start of the collinear overlap between them.

    The fill's arm-proximal part must be a same-strand copy of the arm that reaches the fill's proximal edge and
    starts within `trim_max_arm_tip_bp` of the arm tip, so the join excises only a short, non-telomeric tip and the
    copied part of the fill. Returns (trimmed fill, placement, trim record) or None.
    """
    side, a, b = fill["side"], *placement
    window = settings["trim_window_bp"]
    if side == "5p":
        sequence, arm = fill["sequence"], target[:window]
    else:
        sequence, arm = reverse_complement(fill["sequence"]), reverse_complement(target[-window:])
    length = len(sequence)
    work.mkdir(parents=True, exist_ok=True)
    (work / "trim_fill.fa").write_text(f">fill\n{sequence}\n")
    (work / "trim_arm.fa").write_text(f">arm\n{arm}\n")
    result = subprocess.run(["minimap2", "-c", "-x", "asm10", "-t", str(threads), str(work / "trim_arm.fa"),
                             str(work / "trim_fill.fa")], capture_output=True, text=True, check=True)
    hits = []
    for line in result.stdout.splitlines():
        row = line.split("\t")
        hit = {"q0": int(row[2]), "q1": int(row[3]), "t0": int(row[7]), "t1": int(row[8]), "n": int(row[10])}
        if (row[4] == "+" and hit["n"] >= settings["trim_min_overlap_bp"]
                and int(row[9]) >= settings["trim_min_identity"] * hit["n"]
                and hit["q1"] >= length - settings["trim_edge_bp"] and hit["t0"] <= settings["trim_max_arm_tip_bp"]):
            hits.append(hit)
    for hit in sorted(hits, key=lambda h: -h["n"]):
        found = junction(sequence, arm, hit)
        if found is None:
            continue
        i, j = found
        if side == "5p":
            tip, new_placement = target[b:j], (0, j)
            kept = sequence[:i]
        else:
            cut = len(target) - j
            tip, new_placement = target[cut:a], (cut, len(target))
            kept = reverse_complement(sequence[:i])
        if j < (b if side == "5p" else len(target) - a) or not kept or telomeric(tip, motif, side, policy):
            continue
        trimmed = dict(fill, sequence=kept, signature=kept)
        record = {"original_fill_bp": len(fill["sequence"]), "kept_fill_bp": len(kept),
                  "dropped_fill_bp": len(fill["sequence"]) - len(kept),
                  "original_reference_interval": [a, b], "placement": list(new_placement), "arm_bases_replaced": len(tip),
                  "overlap_bp": hit["n"]}
        return trimmed, new_placement, record
    return None


def apply_read_fallbacks(reference, base, plan_path, manifests, walker_dir, rdna_dir, closure_rows, chromosomes,
                         motif, policy, work, evidence, threads=4):
    """Apply at most one fill per open end and one per untouched rDNA gap; report every candidate.

    An applied fill that already contains an unplaced record places it: the record leaves the delivery and is
    listed as a placed record of the fill, in read_fallbacks.json and the assembly plan.
    """
    reference_records = {name: seq.upper() for name, seq in read_fasta(reference)}
    lengths = {name: len(seq) for name, seq in reference_records.items()}
    fills = candidates(manifests, walker_dir, rdna_dir, lengths, chromosomes)
    if not fills:
        return base, plan_path, []
    base_records = dict(read_fasta(base))
    targets = {name: seq.upper() for name, seq in base_records.items()}
    layout = json.loads(plan_path.read_text()) if plan_path else reference_layout(base_records, sha256(reference))
    closed_ends, closed_spans = set(), {}
    for row in closure_rows:
        if row["status"] == "accepted":
            closed_ends.add((row["record"], row["side"]))
            closed_spans.setdefault(row["record"], []).append(tuple(row["splice"]["reference"]))
    settings = policy["fallback"]
    accepted, ends_taken = {}, {}
    pending = sorted((fill for fill in fills if "status" not in fill),
                     key=lambda fill: (fill["side"] is None, fill["record"], fill["side"] or "", fill["priority"], fill["id"]))
    for fill in pending:
        record = fill["record"]
        if fill["side"] and (taken := ends_taken.get((record, fill["side"]))):
            fill.update(status="superseded", reason=f"superseded_by_read_fallback:{taken}")
            continue
        placement, status, reason = place(fill, reference_records[record], targets.get(record, ""), closed_ends,
                                          closed_spans, settings["guard_bp"], settings["flank_bp"])
        if placement is None:
            fill.update(status=status, reason=reason)
            continue
        earlier = accepted.setdefault(record, [])
        if any(x < placement[1] and placement[0] < y or x == y == placement[0] for (x, y), _ in earlier):
            fill.update(status="withheld", reason="overlaps_another_fallback")
            continue
        graph_spans = [(part["start"], targets[record][part["start"]:part["end"]])
                       for part in layout["objects"][record]["parts"]
                       if "gap" not in part and part["source"] not in NON_GRAPH_SOURCES]
        fill["overlap"] = measure(fill, placement, targets[record], graph_spans,
                                  [(span, f["sequence"]) for span, f in earlier], motif, policy)
        reason = judge(fill, placement, targets[record], fill["overlap"], motif, policy)
        if reason == "sequence_already_present_on_arm" and fill["source"] == "telomere_walker" and fill["side"]:
            trimmed = trim_fill(fill, placement, targets[record], settings, motif, policy, work / "trim", threads)
            if trimmed:
                candidate, new_placement, trim = trimmed
                candidate["overlap"] = measure(candidate, new_placement, targets[record], graph_spans,
                                               [(span, f["sequence"]) for span, f in earlier], motif, policy)
                if judge(candidate, new_placement, targets[record], candidate["overlap"], motif, policy) is None:
                    trim["original_overlap"] = fill["overlap"]
                    fill.update(candidate, trim=trim)
                    placement, reason = new_placement, None
        if reason:
            fill.update(status="withheld", reason=reason)
            continue
        fill.update(status="applied", reason="graph_open_read_fill_trimmed" if "trim" in fill else "graph_open_read_fill")
        earlier.append((placement, fill))
        if fill["side"]:
            ends_taken[record, fill["side"]] = fill["id"]
    inventory = []
    if any(accepted.values()):
        sequences = evidence / "read_fallback_sequences.fasta"
        with sequences.open("w") as handle:
            for fill in fills:
                if fill["status"] == "applied":
                    handle.write(f">{fill['id']}\n{fill['sequence']}\n")
        placed = placed_records(base_records, chromosomes, sequences,
                                {f["id"] for f in fills if f["status"] == "applied" and f["source"] != "rdna_cassette"},
                                policy, work, threads)
        for entry in placed.values():
            next(f for f in fills if f["id"] == entry["fill"]).setdefault("placed_records", []).append(entry)
        output = work / "read_fallback_assembly.fa"
        with output.open("w") as fasta:
            for record, seq in base_records.items():
                if record in placed:
                    del layout["objects"][record]
                    continue
                obj, parts, offset, cursor, pieces = layout["objects"][record], [], 0, 0, []
                for (a, b), fill in sorted(accepted.get(record, []), key=lambda item: item[0]):
                    offset = append_layout_slice(parts, obj, cursor, a, offset)
                    pieces.append(seq[cursor:a])
                    fill["final_interval"] = {"record": record, "start": offset, "end": offset + len(fill["sequence"])}
                    for s, e, gap in assembly_intervals(fill["sequence"], None):
                        part = {"start": offset + s, "end": offset + e}
                        part.update({"gap": fill["gap"]} if gap else {
                            "source": fill["source"], "record": fill["id"], "strand": "+", "source_start": s,
                            "source_end": e, "source_sha256": hashlib.sha256(fill["sequence"].encode()).hexdigest()})
                        parts.append(part)
                    offset += len(fill["sequence"])
                    pieces.append(fill["sequence"])
                    cursor = b
                offset = append_layout_slice(parts, obj, cursor, len(seq), offset)
                pieces.append(seq[cursor:])
                obj["parts"] = parts
                final = "".join(pieces)
                fasta.write(f">{record}\n")
                for start in range(0, len(final), 60):
                    fasta.write(final[start:start + 60] + "\n")
        layout["placed_records"] = sorted(placed.values(), key=lambda entry: entry["record"])
        layout.setdefault("base_fasta_sha256", sha256(base))
        layout["fasta_sha256"] = sha256(output)
        for source in FALLBACK_SOURCES:
            layout["sources"][source] = sha256(sequences)
        plan_path = work / "read_fallback_plan.json"
        plan_path.write_text(json.dumps(layout, indent=2) + "\n")
        base = output
    for fill in fills:
        row = {key: fill[key] for key in ("id", "source", "record", "side", "kind", "status", "reason")}
        if "start" in fill:
            row.update(reference_interval=[fill["start"], fill["end"]], fill_bp=len(fill["sequence"]),
                       fill_sha256=hashlib.sha256(fill["sequence"].encode()).hexdigest())
        if "overlap" in fill:
            row["overlap"] = fill["overlap"]
        if "final_interval" in fill:
            row["final_interval"] = fill["final_interval"]
        if "trim" in fill:
            row["trim"] = fill["trim"]
        if "placed_records" in fill:
            row["placed_records"] = fill["placed_records"]
        inventory.append(row)
    (evidence / "read_fallbacks.json").write_text(json.dumps({"version": 1, "fallbacks": inventory}, indent=2) + "\n")
    return base, plan_path, inventory
