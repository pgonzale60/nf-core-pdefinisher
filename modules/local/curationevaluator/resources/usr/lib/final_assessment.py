"""Route-independent assessment of a delivered nuclear FASTA/AGP package.

Both the BAM-evidence route (pde_evaluate_curation.py) and the graph-assisted route
(scripts/gfapdefinisher_handoff.py) call assess_final_assembly(), so a given final
FASTA/AGP plus end evidence receives the same classification whichever route made it.

End states, from the final sequence and explicit evidence only:
  germline_cap       canonical tract at the final tip, no somatic-boundary call
  somatic_boundary   explicit somatic-boundary call with breaksite or junction evidence
  unresolved         anything else; a telomeric soft clip alone never decides an end

A nuclear gap is credited as an rDNA placeholder only when its AGP row carries the rDNA array provenance
(gap type "repeat", linkage "yes", evidence "unspecified", or "proximity_ligation" once
asm-format --qc-overlaps in ASMFORMATQC has normalized it) and sequence components
flank it on both sides. Length and proximity to an rDNA tract are never consulted.

A satellite-scaffold junction (gap type "telomere", linkage "yes", same flank rule) is tracked in its own
bucket: it is neither an rDNA placeholder nor an unsupported baseline gap, but it is still a gap, so a
chromosome carrying one is not a finished germline T2T.
"""

import re

MITOCHONDRIAL_IDS = {"chrmt", "chrm", "mt", "scaffold_mt", "mitochondrion", "mitochondria"}
# asm-format (no flag to prevent it) turns every N gap into U/proximity_ligation but keeps the gap type, so type + linkage identify the kind.
RDNA_GAP_EVIDENCE = ("unspecified", "proximity_ligation")
SATELLITE_GAP_TYPE = "telomere"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def terminal_repeats(sequence, motif, side, max_tip_gap=25):
    """Count canonical telomere repeat bp in the terminal tract, bridging small indels/variants."""
    if side == "3p":
        sequence = sequence[::-1]
        motif = motif[::-1]
    k = len(motif)
    max_internal_gap = 2 * k
    rotations = (motif[i:] + motif[:i] for i in range(k))
    pattern = re.compile("|".join(rotations))
    match = pattern.search(sequence, 0, min(len(sequence), max_tip_gap + k))
    if match is None:
        return 0
    tract_bp = match.end() - match.start()
    pos = match.end()
    while pos < len(sequence):
        nxt = pattern.search(sequence, pos, min(len(sequence), pos + max_internal_gap + k))
        if nxt is None:
            break
        tract_bp += nxt.end() - nxt.start()
        pos = nxt.end()
    return tract_bp


def end_tract_bp(sequence, motif, side):
    """Oriented terminal tract for a forward-strand motif: the 5' end carries its reverse complement."""
    end_motif = motif.translate(COMPLEMENT)[::-1] if side == "5p" else motif
    return terminal_repeats(sequence.upper(), end_motif, side)


def read_agp(path):
    """Return {object: [row, ...]} in file order. Rows are 1-based inclusive as written in the AGP."""
    objects = {}
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9:
                raise ValueError(f"Malformed AGP row in {path}: {line!r}")
            row = {"object": parts[0], "start": int(parts[1]), "end": int(parts[2]), "type": parts[4]}
            if parts[4] in ("N", "U"):
                row.update(length=int(parts[5]), gap_type=parts[6], linkage=parts[7], evidence=parts[8])
            objects.setdefault(parts[0], []).append(row)
    return objects


def partition_records(names, chromosomes):
    """Split FASTA record IDs into nuclear chromosomes, mitochondrial records and unplaced scaffolds."""
    nuclear = [name for name in names if name in chromosomes]
    mitochondrial = [name for name in names if name not in chromosomes and name.casefold() in MITOCHONDRIAL_IDS]
    placed = set(nuclear) | set(mitochondrial)
    return nuclear, mitochondrial, [name for name in names if name not in placed]


def _gap_calls(sequence, agp_rows):
    """Classify each N run of one sequence against the AGP rows that describe it."""
    by_span = {(row["start"], row["end"]): index for index, row in enumerate(agp_rows) if row["type"] in ("N", "U")}
    calls = []
    for run in re.finditer(r"N+", sequence.upper()):
        start, end = run.start() + 1, run.end()
        index = by_span.get((start, end))
        call = {"start": start, "end": end, "length": end - start + 1, "kind": "other", "basis": "no AGP gap row"}
        if index is not None:
            row = agp_rows[index]
            provenance = (row["gap_type"], row["linkage"], row["evidence"])
            call["basis"] = "/".join(provenance)
            flanked = (
                0 < index < len(agp_rows) - 1
                and agp_rows[index - 1]["type"] == "W" and agp_rows[index + 1]["type"] == "W"
            )
            if provenance[:2] == ("repeat", "yes") and provenance[2] in RDNA_GAP_EVIDENCE:
                kind = "rdna"
            elif provenance[:2] == (SATELLITE_GAP_TYPE, "yes") and provenance[2] in RDNA_GAP_EVIDENCE:
                kind = "satellite_scaffold"
            else:
                kind = "other"
            if kind != "other":
                if flanked:
                    call["kind"] = kind
                else:
                    call["basis"] += " (not anchored on both sides)"
        calls.append(call)
    return calls


def classify_end(tract_present, evidence):
    """Return (state, basis) for one chromosome end. `evidence` carries explicit calls only:
    germline_edit  a recorded edit placed the tract at this end
    somatic_boundary  the end was called a somatic diminution boundary
    breakpoint  breaksite coordinate or telomeric junction reads supporting that call
    """
    if tract_present and evidence.get("germline_edit"):
        return "germline_cap", "edit_placed_tract"
    if evidence.get("somatic_boundary") and evidence.get("breakpoint"):
        return "somatic_boundary", "somatic_boundary_call_with_junction"
    if tract_present:
        return "germline_cap", "final_tract"
    if evidence.get("somatic_boundary"):
        return "unresolved", "somatic_boundary_call_without_junction"
    if evidence.get("breakpoint"):
        return "unresolved", "soft_clips_without_assignment"
    return "unresolved", "no_tract"


def assess_final_assembly(sequences, agp, chromosomes, motif, min_repeats, end_evidence=None, chromosome_order=None):
    """Assess final sequences against their AGP.

    sequences: {record_id: sequence}; agp: result of read_agp(); chromosomes: nuclear IDs;
    end_evidence: {(chrom, side): {...}} as documented in classify_end.
    """
    missing = sorted(set(chromosomes) - set(sequences))
    if missing:
        raise ValueError(f"Final assembly is missing chromosome IDs: {missing}")
    end_evidence = end_evidence or {}
    nuclear, mitochondrial, unplaced = partition_records(list(sequences), set(chromosomes))
    if chromosome_order:
        nuclear = [name for name in chromosome_order if name in nuclear]
    min_tract_bp = min_repeats * len(motif)

    ends = []
    for chrom in nuclear:
        for side in ("5p", "3p"):
            tract = end_tract_bp(sequences[chrom], motif, side)
            state, basis = classify_end(tract >= min_tract_bp, end_evidence.get((chrom, side), {}))
            ends.append({"chrom": chrom, "side": side, "tract_bp": tract, "state": state, "basis": basis})

    gaps = {"nuclear": [], "mitochondrial": [], "unplaced": []}
    for group, names in (("nuclear", nuclear), ("mitochondrial", mitochondrial), ("unplaced", unplaced)):
        for name in names:
            for call in _gap_calls(sequences[name], agp.get(name, [])):
                gaps[group].append({"object": name, **call})

    rdna = [gap for gap in gaps["nuclear"] if gap["kind"] == "rdna"]
    satellite = [gap for gap in gaps["nuclear"] if gap["kind"] == "satellite_scaffold"]
    unsupported = [gap for gap in gaps["nuclear"] if gap["kind"] == "other"]
    counts = {state: sum(1 for end in ends if end["state"] == state)
              for state in ("germline_cap", "somatic_boundary", "unresolved")}
    end_caps_complete = bool(ends) and counts["unresolved"] == 0
    return {
        "nuclear_chromosomes": nuclear,
        "mitochondrial_records": mitochondrial,
        "unplaced_records": unplaced,
        "min_tract_bp": min_tract_bp,
        "ends": ends,
        "end_counts": counts,
        "end_caps_complete": end_caps_complete,
        "gaps": gaps,
        "supported_rdna_gaps": len(rdna),
        "satellite_scaffold_gaps": satellite,
        "unsupported_nuclear_gaps": unsupported,
        "finished_germline_t2t": bool(ends) and counts["germline_cap"] == len(ends) and not unsupported and not satellite,
    }


END_TSV_FIELDS = ("chrom", "side", "tract_bp", "state", "basis")


def end_tsv_lines(assessment):
    yield "\t".join(END_TSV_FIELDS)
    for end in assessment["ends"]:
        yield "\t".join(str(end[field]) for field in END_TSV_FIELDS)
