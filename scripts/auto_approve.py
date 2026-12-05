"""Generate the recipe and approval documents a curator would write, for single-pass delivery.

Auto mode only drafts inputs. The handoff then judges them with the same vetoes as reviewed
approvals (closure_veto, closure_splice, lift_patch), so a generated approval can be withheld.
"""

import gzip
import json
import re
from collections import defaultdict

from approved_hifi_patches import candidate_patches, reverse_complement
from curation_edit_plan import closure_splice, scaffold_continuous, sha256_text, spanning_ids, terminal_port
from package_reviewed_assembly import read_fasta, sha256, terminal_repeats

GAP = re.compile(r"N+")
TIP_BP = 1000
GENERATED_BY = "auto_approve"


def load_policy(path):
    policy = json.loads(path.read_text())
    required = ("min_mapq", "min_scaffold_coverage", "allowed_statuses", "exclude_categories",
                "min_distinguishing_molecules", "anchor_bp", "anchor_step_bp", "max_anchor_attempts",
                "cap_min_repeats", "recipe", "fallback", "gap_edits")
    if missing := [key for key in required if key not in policy]:
        raise ValueError(f"Auto-approve policy lacks {', '.join(missing)}")
    return policy


def merged_bp(intervals):
    total, end = 0, -1
    for start, stop in sorted(intervals):
        if stop > end:
            total += stop - max(start, end)
            end = stop
    return total


def scaffold_assignments(paf_rows, lengths, chromosomes, policy):
    """Assign each curated chromosome the one finish scaffold that covers most of it."""
    spans = defaultdict(list)
    strand_bp = defaultdict(lambda: defaultdict(int))
    for scaffold, _, _, _, strand, record, _, start, end, _, _, mapq in paf_rows:
        if record in chromosomes and mapq >= policy["min_mapq"]:
            spans[scaffold, record].append((start, end))
            strand_bp[scaffold, record][strand] += end - start
    covering = defaultdict(list)
    for (scaffold, record), intervals in spans.items():
        if merged_bp(intervals) >= policy["min_scaffold_coverage"] * lengths[record]:
            covering[record].append(scaffold)
    claims = defaultdict(list)
    for record, scaffolds in covering.items():
        for scaffold in scaffolds:
            claims[scaffold].append(record)
    assigned, reasons = {}, {}
    for record in sorted(chromosomes):
        scaffolds = covering.get(record, [])
        if not scaffolds:
            reasons[record] = "no_finish_scaffold_covers_chromosome"
        elif len(scaffolds) > 1:
            reasons[record] = "rival_finish_scaffolds_cover_chromosome"
        elif len(claims[scaffolds[0]]) > 1:
            reasons[record] = "finish_scaffold_covers_several_chromosomes"
        else:
            scaffold = scaffolds[0]
            votes = strand_bp[scaffold, record]
            assigned[record] = (scaffold, max(votes, key=lambda strand: (votes[strand], strand == "+")))
    return assigned, reasons


def agp_terminal_components(agp):
    """First and last sequence component of each finish scaffold, in scaffold orientation."""
    ends = {}
    with agp.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            columns = line.split("#", 1)[0].rstrip().split("\t")
            if columns[4] in ("N", "U"):
                continue
            component = {"record": columns[5], "start": int(columns[6]) - 1, "end": int(columns[7]),
                         "strand": columns[8]}
            first, _ = ends.get(columns[0], (component, None))
            ends[columns[0]] = (first, component)
    return ends


def graph_segments(gfa, names):
    opener = gzip.open if gfa.suffix == ".gz" else open
    found = {}
    with opener(gfa, "rt") as handle:
        for line in handle:
            if line.startswith("S\t"):
                _, name, sequence, *_ = line.rstrip("\n").split("\t")
                if name in names:
                    found[name] = sequence.upper()
    return found


def flip(strand):
    return "-" if strand == "+" else "+"


def oriented(sequence, strand):
    return sequence if strand == "+" else reverse_complement(sequence)


def telomeric(sequence, motif, side, policy):
    """A canonical telomere tract of at least cap_min_repeats copies at the very tip, as the delivery reports it."""
    tip, end_motif = (sequence[:TIP_BP], reverse_complement(motif)) if side == "5p" else (sequence[-TIP_BP:], motif)
    return terminal_repeats(tip, end_motif, side) >= policy["cap_min_repeats"] * len(motif)


def build_recipe(scaffolds_fasta, scaffolds_agp, paf_rows, reference, primary_gfa, chromosomes, motif, policy):
    """Draft one finish-scaffold recipe chromosome per curated chromosome whose scaffold has a graph cap.

    `reasons` explains every chromosome: why it is excluded, or which ends it caps and why any end stays open.
    """
    reference_lengths = {name: len(seq) for name, seq in read_fasta(reference)}
    assigned, reasons = scaffold_assignments(paf_rows, reference_lengths, chromosomes & reference_lengths.keys(),
                                             policy)
    wanted = {scaffold for scaffold, _ in assigned.values()}
    sequences = {name: seq.upper() for name, seq in read_fasta(scaffolds_fasta) if name in wanted}
    terminals = agp_terminal_components(scaffolds_agp)
    caps_needed = {part["record"] for scaffold in wanted for part in terminals.get(scaffold, ())}
    segments = graph_segments(primary_gfa, caps_needed)
    cap_bp = policy["recipe"]["cap_match_bp"]
    entries = []
    for record, (scaffold, strand) in sorted(assigned.items()):
        sequence = oriented(sequences[scaffold], strand)
        first, last = terminals.get(scaffold, (None, None))
        if first is None:
            reasons[record] = "finish_scaffold_absent_from_agp"
            continue
        # Scaffold orientation onto the curated chromosome decides which terminal component caps which end.
        outer = {"5p": first, "3p": last} if strand == "+" else {"5p": last, "3p": first}
        caps, open_ends = {}, []
        for side, component in outer.items():
            cap_strand = component["strand"] if strand == "+" else flip(component["strand"])
            segment = segments.get(component["record"])
            cap = {"source": "primary", "record": component["record"], "strand": cap_strand}
            if segment is None:
                reason = "terminal_component_not_a_primary_unitig"
            else:
                cap_seq = oriented(segment, cap_strand)
                matches = (sequence[:cap_bp] == cap_seq[:cap_bp] if side == "5p"
                           else sequence[-cap_bp:] == cap_seq[-cap_bp:])
                reason = None if len(cap_seq) >= cap_bp and matches else "terminal_unitig_trimmed_in_scaffold"
            if reason is None and not telomeric(sequence, motif, side, policy):
                reason = "scaffold_end_lacks_telomere_tract"
            if reason:
                open_ends.append(f"{side}:{reason}")
            else:
                caps[side] = cap
        if not caps:
            reasons[record] = ";".join(open_ends)
            continue
        # An open end keeps the curated sequence; only a capped end can carry an approved closure.
        reasons[record] = ";".join([f"caps:{','.join(caps)}", *(f"open_{end}" for end in open_ends)])
        entries.append({
            "name": record, "parts": [{"source": "finish", "record": scaffold, "strand": strand}],
            **{f"cap_{side}": cap for side, cap in caps.items()}, "gap_count": len(GAP.findall(sequence)),
        })
    recipe = {"version": 1, **policy["recipe"], "generated_by": GENERATED_BY,
              "reference_sha256": sha256(reference), "chromosomes": entries}
    return recipe, reasons


def curate_failure_record(recipe, message):
    """Map a curate error message back to the recipe chromosome it names."""
    for entry in recipe["chromosomes"]:
        names = {entry["name"], *(entry[key]["record"] for key in ("cap_5p", "cap_3p") if key in entry),
                 *(part["record"] for part in entry["parts"] if "record" in part)}
        if any(re.search(rf"(?<![\w.]){re.escape(name)}(?![\w.])", message) for name in names):
            return entry["name"]
    return None


def anchored_closure(entry, spans, reference_records, reviewed_records, policy):
    """Slide an anchor inward from the outer edge of the curated alignment until it validates."""
    record, side = entry["record"], entry["side"]
    bp, step = policy["anchor_bp"], policy["anchor_step_bp"]
    reference = reference_records[record].upper()
    last_reason = "no_curated_alignment_span_for_anchor"
    for span in spans:
        starts = (range(span["start"], span["end"] - bp + 1, step) if side == "5p"
                  else range(span["end"] - bp, span["start"] - 1, -step))
        for attempt, start in enumerate(starts):
            if attempt >= policy["max_anchor_attempts"]:
                break
            forward = reference[start:start + bp]
            if "N" in forward:
                last_reason = "inward_anchor_contains_gap"
                continue
            outer = forward if side == "5p" else reverse_complement(forward)
            candidate = {**entry, "inward_anchor": {"start": start, "bp": bp, "sha256": sha256_text(outer)}}
            splice, reason = closure_splice(candidate, reference_records, reviewed_records)
            if splice:
                return candidate, None
            last_reason = reason
            if reason == "closure_absent_from_accepted_assembly":
                return None, reason
    return None, last_reason


def closure_approvals(proposals, typed_ends, layout, reference_records, reviewed_records, chromosomes, policy):
    """Draft per-end closure approvals; every abstention keeps its reason."""
    min_mapq = policy["min_mapq"]
    graph_ends = [p for p in proposals if p["source"] == "graph" and p["kind"] == "graph_end_candidate"]
    claims = defaultdict(set)
    placements = {}
    for proposal in graph_ends:
        end_id = proposal["id"].removeprefix("graph:")
        hits = {(a["record"], a["side"], a["strand"]) for a in proposal["evidence"]["reference_alignments"]
                if a["mapq"] >= min_mapq and a["record"] in chromosomes}
        placements[end_id] = hits
        # A graph end placed on several curated ends (a shared subtelomere) abstains itself and claims none of them.
        if len(hits) == 1:
            record, side, _ = next(iter(hits))
            claims[record, side].add(end_id)
    typed_candidates = {c["candidate_id"]: c for end in typed_ends.values() for c in end["candidates"]}
    closures, decisions = [], []
    for proposal in sorted(graph_ends, key=lambda p: p["id"]):
        end_id = proposal["id"].removeprefix("graph:")
        evidence = proposal["evidence"]
        hits = placements[end_id]
        entry, reason = None, None
        if len({(record, side) for record, side, _ in hits}) != 1 or len(hits) != 1:
            reason = "no_unique_nuclear_placement" if not hits else "several_curated_placements"
        elif len(claims[next(iter(hits))[:2]]) > 1:
            reason = "curated_end_claimed_by_several_graph_ends"
        elif evidence["graph_category"] in policy["exclude_categories"]:
            reason = f"excluded_category_{evidence['graph_category']}"
        elif end_id not in typed_ends:
            record, side, strand = next(iter(hits))
            if not scaffold_continuous(evidence, evidence["horizon_port"], layout, record, side):
                reason = "typed_graph_evidence_required"
            else:
                entry, reason = anchored_closure(
                    {"end_id": end_id, "record": record, "side": side, "strand": strand, "port": evidence["horizon_port"]},
                    matching_spans(evidence, record, side, strand, min_mapq), reference_records, reviewed_records, policy)
        else:
            record, side, strand = next(iter(hits))
            eligible = [c for c in typed_ends[end_id]["candidates"] if c["status"] in policy["allowed_statuses"]]
            if len(eligible) != 1:
                reason = "no_single_unique_or_preferred_candidate" if not eligible else "several_eligible_candidates"
            else:
                chosen = eligible[0]
                competitors = set().union(*(spanning_ids(typed_candidates[cid])
                                            for cid in chosen["competing_candidate_ids"]))
                molecules = spanning_ids(chosen)
                if any(tag.startswith("partial") for tag in chosen["legacy_evidence"]):
                    reason = "partial_walk_cannot_approve_join"
                elif len(molecules - competitors) < policy["min_distinguishing_molecules"]:
                    reason = "too_few_distinguishing_spanning_molecules"
                elif terminal_port(layout, record, side) != chosen["distal_port"]:
                    reason = "port_not_at_reviewed_chromosome_end"
                else:
                    draft = {"end_id": end_id, "record": record, "side": side, "strand": strand,
                             "port": chosen["distal_port"], "molecule_ids": sorted(molecules)}
                    entry, reason = anchored_closure(draft, matching_spans(evidence, record, side, strand, min_mapq),
                                                     reference_records, reviewed_records, policy)
        if entry:
            closures.append(entry)
        decisions.append({"item": "graph_end", "id": end_id, "decision": "approved" if entry else "abstained",
                          "reason": reason or "policy_criteria_met"})
    return closures, decisions


def matching_spans(evidence, record, side, strand, min_mapq):
    """Curated alignment spans of this end, outermost first."""
    return sorted((s for s in evidence["reference_alignment_spans"]
                   if (s["record"], s["side"], s["strand"]) == (record, side, strand) and s["mapq"] >= min_mapq),
                  key=lambda s: s["start"] if side == "5p" else -s["end"])


def closure_document(closures, reference, graph, recipe):
    return {"version": 1, "generated_by": GENERATED_BY, "reference_sha256": sha256(reference),
            "graph_sha256": sha256(graph), "recipe_sha256": sha256(recipe), "closures": closures}


def patch_approvals(reference, manifests, payloads):
    """Approve every resolver patch with a valid payload; lift_patch still decides placement."""
    patches, decisions = [], []
    for name, patch in sorted(candidate_patches(manifests, payloads).items()):
        approved = patch["patch_sha256"] is not None
        if approved:
            patches.append({"gap_id": name, "patch_sha256": patch["patch_sha256"]})
        decisions.append({"item": "hifi_patch", "id": name, "decision": "approved" if approved else "abstained",
                          "reason": "valid_resolver_payload" if approved else "invalid_patch_fasta"})
    document = {"version": 1, "generated_by": GENERATED_BY, "reference_sha256": sha256(reference),
                "patches": patches}
    return document, decisions
