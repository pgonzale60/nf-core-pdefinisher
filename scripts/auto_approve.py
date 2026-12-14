"""Ladder-only automatic end edits from the per-end ledger.

The only sequence auto mode may add to a chromosome is a slice of one named read or unitig that the ledger
(`<sample>.end_ledger.tsv`) cites as `patch_source` for a CAP row. Everything else, every end the ladder does not
call CAP and every gap edit, is written to recipe_proposals.json for owner review and applied only through a
reviewed recipe. Without a ledger nothing is applied.

patch_source is `<read|unitig|frozen>:<record_id>:<start>-<end>:<+|->`: the zero-based half-open slice of the record,
reverse-complemented when the strand is `-` to give the chromosome orientation.
"""

import csv
import json
import re

from package_reviewed_assembly import append_layout_slice, reverse_complement, sha256, terminal_repeats

GENERATED_BY = "auto_approve"
# Each source type may live in one of several inputs; a record ID must be found in exactly one of them.
SOURCE_LABELS = {"read": ("hifi", "ont"), "unitig": ("primary", "raw")}
REQUIRED_POLICY = ("min_tract_repeats", "min_flank_bp", "min_reads_beyond_somatic", "gap_edits")


def load_policy(path):
    policy = json.loads(path.read_text())
    if missing := [key for key in REQUIRED_POLICY if key not in policy]:
        raise ValueError(f"Auto-approve policy lacks {', '.join(missing)}")
    return policy


def read_ledger(path):
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        if not row.get("chrom") or row.get("end") not in ("5p", "3p"):
            raise ValueError(f"End ledger row without a chromosome end: {row}")
    return rows


def parse_patch_source(text):
    """(type, record, start, end, strand) of a patch_source, or None when the ledger names no slice."""
    match = re.fullmatch(r"(read|unitig|frozen):(.+):(\d+)-(\d+):([+-])", (text or "").strip())
    if not match:
        return None
    kind, record, start, end, strand = match.groups()
    return kind, record, int(start), int(end), strand


def wanted_records(rows):
    """Source labels and record IDs the ledger's read and unitig slices need."""
    wanted = {}
    for row in rows:
        source = parse_patch_source(row.get("patch_source"))
        if source and source[0] in SOURCE_LABELS:
            for label in SOURCE_LABELS[source[0]]:
                wanted.setdefault(label, set()).add(source[1])
    return wanted


def count(value):
    return int(value) if re.fullmatch(r"\d+", (value or "").strip()) else None


def ladder_gate(row, policy):
    """Reason the ledger row fails the ladder rule for an automatic edit, else None."""
    if row.get("call") != "CAP":
        return f"call_{(row.get('call') or 'missing').lower()}_is_not_cap"
    source = parse_patch_source(row.get("patch_source"))
    if source is None:
        return "no_patch_source_slice"
    if source[0] not in SOURCE_LABELS:
        return f"patch_source_{source[0]}_is_not_a_read_or_unitig"
    if source[2] >= source[3]:
        return "empty_patch_source_slice"
    tract = count(row.get("tract_repeats"))
    if tract is None or tract < policy["min_tract_repeats"]:
        return "tract_repeats_below_ladder_minimum"
    crossing = count(row.get("crossing_reads"))
    if crossing is None or crossing < policy["min_reads_beyond_somatic"]:
        return "fewer_than_ladder_minimum_molecules_beyond_somatic_cluster"
    return None


def oriented_slice(sequence, start, end, strand):
    """The cited slice in chromosome orientation and its coordinates in the oriented record."""
    if not 0 <= start < end <= len(sequence):
        return None, None
    if strand == "+":
        return sequence[start:end], (start, end)
    return reverse_complement(sequence[start:end]), (len(sequence) - end, len(sequence) - start)


def anchor_offset(chromosome, piece, side, flank_bp):
    """Where the chromosome's own terminal `flank_bp` occurs, exactly once and gap-free, in the oriented slice."""
    tip = chromosome[:flank_bp] if side == "5p" else chromosome[-flank_bp:]
    if len(tip) < flank_bp or "N" in tip:
        return None, "chromosome_tip_too_short_or_gapped_for_flank_anchor"
    position = piece.find(tip)
    if position < 0:
        return None, "flank_anchor_not_found_in_patch_source"
    if piece.find(tip, position + 1) >= 0:
        return None, "flank_anchor_not_unique_in_patch_source"
    return position, None


def extend_end(chromosome, side, piece, motif, policy):
    """Slice-supplied bases to add at the end of the chromosome, as (bases, offset into piece) or a rejection reason.

    The slice must carry the chromosome's own tip exactly once (so only bases beyond the tip are new) and end in a
    telomere tract of at least min_tract_repeats copies at the distal tip.
    """
    position, reason = anchor_offset(chromosome.upper(), piece.upper(), side, policy["min_flank_bp"])
    if reason:
        return None, reason
    flank = policy["min_flank_bp"]
    added = piece[:position] if side == "5p" else piece[position + flank:]
    if not added:
        return None, "patch_source_adds_no_sequence_beyond_the_chromosome_end"
    end_motif = reverse_complement(motif) if side == "5p" else motif
    if terminal_repeats(added.upper(), end_motif, side) < policy["min_tract_repeats"] * len(motif):
        return None, "added_sequence_does_not_end_in_a_full_telomere_tract"
    return (added, position if side == "5p" else position + flank), None


def apply_end_edit(records, layout, row, source_record, label, motif, policy):
    """Add the cited slice's bases beyond the chromosome tip; return the end edit or a rejection reason."""
    _, record, start, end, strand = parse_patch_source(row["patch_source"])
    piece, bounds = oriented_slice(source_record, start, end, strand)
    if piece is None:
        return None, "patch_source_slice_outside_record"
    chrom, side = row["chrom"], row["end"]
    result, reason = extend_end(records[chrom], side, piece, motif, policy)
    if reason:
        return None, reason
    added, cut = result
    # Coordinates of the added bases in the oriented source record.
    source_start, source_end = (bounds[0], bounds[0] + cut) if side == "5p" else (bounds[0] + cut, bounds[1])
    obj = layout["objects"][chrom]
    inserted = {"source": label, "record": record, "strand": strand, "source_start": source_start,
                "source_end": source_end}
    total = len(records[chrom])
    parts = []
    if side == "5p":
        parts.append({"start": 0, "end": len(added), **inserted})
        append_layout_slice(parts, obj, 0, total, len(added))
    else:
        offset = append_layout_slice(parts, obj, 0, total, 0)
        parts.append({"start": offset, "end": offset + len(added), **inserted})
        offset += len(added)
    records[chrom] = added + records[chrom] if side == "5p" else records[chrom] + added
    obj["parts"] = parts
    obj.setdefault("caps", {})[side] = {"source": label, "record": record}
    return {"chrom": chrom, "end": side, "patch_source": row["patch_source"], "source": label,
            "added_bp": len(added), "tract_repeats": count(row["tract_repeats"]),
            "crossing_reads": count(row["crossing_reads"])}, None


def apply_end_edits(rows, records, layout, fetch, motif, policy):
    """Apply every ledger row that meets the ladder rule; return (applied edits, proposals, decisions).

    `records` and `layout` are edited in place. `fetch(label, record_id)` returns the named source record or None.
    """
    applied, proposals, decisions = [], [], []
    for row in rows:
        identifier = f"{row['chrom']}:{row['end']}"
        reason = ladder_gate(row, policy)
        edit, proposed = None, False
        if reason is None and row["chrom"] not in records:
            reason = "chromosome_not_in_assembly"
        if reason is None:
            kind, record = parse_patch_source(row["patch_source"])[:2]
            found = [(label, sequence) for label in SOURCE_LABELS[kind]
                     if (sequence := fetch(label, record)) is not None]
            if len(found) != 1:
                reason = "patch_source_record_not_found" if not found else "patch_source_record_in_several_inputs"
            else:
                label, sequence = found[0]
                edit, reason = apply_end_edit(records, layout, row, sequence.upper(), label, motif, policy)
        if edit:
            applied.append(edit)
        elif row.get("call") in ("CAP", "PROVISIONAL") or parse_patch_source(row.get("patch_source")):
            proposed = True
            proposals.append({"sample": row.get("sample", ""), "chrom": row["chrom"], "end": row["end"],
                              "call": row.get("call"), "patch_source": row.get("patch_source", "."),
                              "tract_repeats": row.get("tract_repeats", ""), "crossing_reads": row.get("crossing_reads", ""),
                              "tract_ended_reads": row.get("tract_ended_reads", ""),
                              "somatic_cluster": row.get("somatic_cluster", ""), "reason": reason})
        decisions.append({"item": "end_edit", "id": identifier, "decision": "applied" if edit else "proposed" if proposed else "none",
                          "reason": "ladder_cap_with_verbatim_source_slice" if edit else reason})
    return applied, proposals, decisions


def proposals_document(ledger, end_proposals, gap_proposals):
    return {"version": 1, "generated_by": GENERATED_BY, "ledger_sha256": sha256(ledger) if ledger else None,
            "end_edits": end_proposals, "gap_edits": gap_proposals}
