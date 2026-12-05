#!/usr/bin/env python3
"""Run graph-guided curation and publish its evidence and assembly."""

import argparse
import csv
import gzip
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import auto_approve
from package_reviewed_assembly import append_layout_slice, package, read_fasta, sha256
from curation_edit_plan import decide, graph_proposals
from approved_hifi_patches import apply_approved_patches, reference_layout
from approved_gap_edits import apply_gap_edits
from read_fallback import apply_read_fallbacks
from duplication_audit import audit as audit_duplications, load_settings as load_audit_settings
from final_assessment import assess_final_assembly, end_tsv_lines, read_agp


GAP = re.compile(r"N+")
PORT = re.compile(r"([^,+\-\[\]]+)([+-])(?:\[[^\]]*\])?")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
ARCHIVE_FILES = (
    "consensus.fasta", "families.tsv", "haplotype_patterns.tsv.gz", "membership.tsv.gz",
    "end_records.tsv.gz", "locus_support.tsv", "MANIFEST.yaml",
)


def rows(path):
    # Graph end catalogs and proposals can contain long lists of candidate endings.
    csv.field_size_limit(sys.maxsize)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_rows(path, fields, records):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def export_graph(gfa, fasta):
    opener = gzip.open if gfa.suffix == ".gz" else open
    with opener(gfa, "rt") as handle, fasta.open("w") as dest:
        for line in handle:
            if line.startswith("S\t"):
                _, name, sequence, *_ = line.rstrip().split("\t")
                if sequence == "*":
                    raise ValueError(f"Graph segment {name} has no sequence")
                dest.write(f">{name}\n{sequence}\n")


def align(target, query, paf, preset, threads):
    with paf.open("w") as handle:
        subprocess.run([
            "minimap2", "-c", "-x", preset, "-t", str(threads), "-N", "50", "--secondary=yes", target, query,
        ], stdout=handle, check=True)


def paf_rows(path):
    with path.open() as handle:
        for line in handle:
            query, qlen, qstart, qend, strand, target, tlen, start, end, matches, span, mapq, *_ = line.split()
            yield (query, int(qlen), int(qstart), int(qend), strand, target, int(tlen),
                   int(start), int(end), int(matches), int(span), int(mapq))


def families_on_graph(archive, targets, out, threads):
    """Project family consensuses and keep all passing placements with molecule provenance."""
    consensus = archive / "consensus.fasta"
    families = {row["cluster_id"]: row for row in rows(archive / "families.tsv")}
    if set(families) != {name for name, _ in read_fasta(consensus)}:
        raise ValueError("Family table and consensus FASTA must contain the same cluster IDs")
    patterns = defaultdict(list)
    for row in rows(archive / "haplotype_patterns.tsv.gz"):
        patterns[row["cluster_id"]].append(row)
    observations = {row["end_id"]: row for row in rows(archive / "end_records.tsv.gz")}
    members = defaultdict(list)
    for row in rows(archive / "membership.tsv.gz"):
        end = observations[row["end_id"]]
        members[row["cluster_id"]].append({
            "end_id": end["end_id"], "molecule_id": end["read_id"], "read_end": end["read_end"],
            "tract_start": int(end["tract_start"]), "tract_end": int(end["tract_end"]),
        })
    if (set(patterns) | set(members)) - set(families):
        raise ValueError("Haplotype or membership table refers to an unknown family")
    molecule_counts = {family: len({row["molecule_id"] for row in family_members})
                       for family, family_members in members.items()}
    phase_families = [
        {"cluster_id": family, "members": sorted(members[family], key=lambda row: row["end_id"]),
         "haplotype_patterns": [{"pattern_id": row["pattern_id"], "read_count": int(row["reads"]), "alleles": row["alleles"]}
                                for row in sorted(patterns[family], key=lambda row: row["pattern_id"])]}
        for family in sorted(families)
    ]
    config = json.loads((archive / "MANIFEST.yaml").read_text())["parameters"]
    min_bp, min_identity = config["mapping_min_bp"], config["mapping_identity"]
    placements = []
    for label, target in targets.items():
        paf = out / f"families_to_{label}.paf"
        align(target, consensus, paf, "asm20", threads)
        for family, _, qstart, qend, strand, record, length, start, end, matches, span, mapq in paf_rows(paf):
            if span >= min_bp and matches / span >= min_identity:
                placements.append(dict(
                    cluster_id=family, source=label, record=record, strand=strand, start=start, end=end,
                    target_bp=length,
                    consensus_start=qstart, consensus_end=qend, matches=matches, alignment_bp=span, mapq=mapq,
                    family_molecules=molecule_counts.get(family, 0),
                    patterns=",".join(sorted(row["pattern_id"] for row in patterns[family])),
                ))
    for name in ARCHIVE_FILES:
        shutil.copyfile(archive / name, out / name)
    return placements, config, phase_families


def report_candidates(catalog, placements, curated_paf, config, out):
    by_unitig = defaultdict(list)
    for hit in placements:
        if hit["source"] == "primary":
            by_unitig[hit["record"]].append(hit)
    alignments = defaultdict(list)
    for hit in paf_rows(curated_paf):
        query, _, _, _, _, _, _, _, _, matches, span, _ = hit
        if span >= config["mapping_min_bp"] and matches / span >= config["mapping_identity"]:
            alignments[query].append(hit)

    annotations = []
    by_curated_end = defaultdict(list)
    for end in rows(catalog):
        name, side = end["object_id"], end["side"]
        candidates = []
        reference_spans = defaultdict(set)
        for _, qlen, qstart, qend, strand, chrom, clen, start, stop, _, _, mapq in alignments[name]:
            flip = strand == "-"
            is_left = (side == "5p") != flip
            target_side = "5p" if is_left else "3p"
            distance = start if is_left else clen - stop
            qdistance = qstart if side == "5p" else qlen - qend
            reaches_tip = distance <= config["reference_end_window_bp"]
            inward_alignment = mapq >= 20 and max(distance, qdistance) < min(qend - qstart, stop - start)
            if (reaches_tip or inward_alignment) and qdistance < qlen - qdistance:
                candidates.append((chrom, target_side, strand, distance, qdistance, mapq))
                reference_spans[(chrom, target_side, strand)].add((start, stop, mapq))
                by_curated_end[chrom, target_side].append(end["end_id"])
        ports = {unitig for unitig, _ in PORT.findall(",".join((end["horizon_port"], end["candidate_endings"])))}
        support = sorted({(p["record"], p["cluster_id"]) for unitig in ports for p in by_unitig[unitig]})
        annotations.append({
            **end,
            "curated_end_candidates": ";".join(":".join(map(str, c)) for c in sorted(set(candidates))),
            "curated_end_alignment_spans": json.dumps([
                {"record": chrom, "side": side, "strand": strand, "start": a, "end": b, "mapq": mapq}
                for (chrom, side, strand), spans in sorted(reference_spans.items()) for a, b, mapq in sorted(spans)
            ], separators=(",", ":")),
            "family_unitig_matches": ";".join(f"{unitig}:{family}" for unitig, family in support),
            "decision": "review_required" if candidates else "unplaced_graph_end",
        })
    with catalog.open() as handle:
        fields = handle.readline().rstrip("\n").split("\t")
    write_rows(out, fields + ["curated_end_candidates", "curated_end_alignment_spans",
                              "family_unitig_matches", "decision"], annotations)
    return by_curated_end


def closure_outcomes(edit_plan):
    """Summarize approved graph closures per curated chromosome end for the end review."""
    return {(row["record"], row["side"]): f"{row['status']}:{row['reason']}:{row['end_id']}"
            for row in edit_plan["graph_closure_approvals"]}


def report_delivery(delivery, candidates, placements, config, recipe, closures, out):
    gaps = defaultdict(list)
    for gap in rows(delivery / "sequence_gaps.tsv"):
        gaps[gap["object"]].append(gap)
    plan = json.loads((delivery / "assembly_plan.json").read_text())["objects"] if recipe else {}
    by_source = defaultdict(list)
    for placement in placements:
        by_source[placement["source"], placement["record"]].append(placement)
    records = []
    for end in rows(delivery / "ends.tsv"):
        chrom, side = end["chromosome"], end["side"]
        chrom_gaps = gaps[chrom]
        gap = (chrom_gaps[0] if side == "5p" else chrom_gaps[-1]) if chrom_gaps else None
        cap = plan.get(chrom, {}).get("caps", {}).get(side)
        family_matches = set()
        if cap:
            source_left = (side == "5p") == (cap.get("strand", "+") == "+")
            for hit in by_source[cap["source"], cap["record"]]:
                distance = hit["start"] if source_left else hit["target_bp"] - hit["end"]
                if distance <= config["reference_end_window_bp"]:
                    family_matches.add(hit["cluster_id"])
        records.append({
            **end,
            "distal_cap_in_layout": "reviewed" if cap else "unverified",
            "reviewed_cap_source": cap["source"] if cap else "",
            "reviewed_cap_record": cap["record"] if cap else "",
            "family_matches_near_reviewed_cap": ",".join(sorted(family_matches)),
            "chromosome_sequence": "contains_placeholders" if gap else "gapless_in_layout",
            "nearest_sequence_gap": f"{gap['start']}-{gap['end']}" if gap else "",
            "nearest_gap_class": gap["gap_class"] if gap else "",
            "nearest_gap_linkage": gap["linkage_status"] if gap else "",
            "graph_end_candidates": ",".join(sorted(set(candidates[chrom, side]))),
            "graph_closure_approval": closures.get((chrom, side), ""),
        })
    write_rows(out, list(records[0]), records)


def delivered_fasta(delivery):
    return next(path for path in (delivery / "assembly.fasta", delivery / "assembly.fasta.gz") if path.is_file())


def assess_delivery(delivery, chromosomes, motif, min_repeats, out, duplications):
    """Run the shared final-assembly evaluator over the packaged nuclear FASTA/AGP."""
    fasta = delivered_fasta(delivery)
    sequences = dict(read_fasta(fasta))
    if (mitochondrial := delivery / "mitochondrial.fasta").is_file():
        sequences.update(read_fasta(mitochondrial))
    plan_path = delivery / "assembly_plan.json"
    objects = json.loads(plan_path.read_text())["objects"] if plan_path.is_file() else {}
    evidence = {
        (chrom, side): {"germline_edit": True}
        for chrom, obj in objects.items() for side in obj.get("caps", {})
    }
    assessment = assess_final_assembly(
        sequences, read_agp(delivery / "assembly.agp"), chromosomes, motif, min_repeats, evidence, sorted(chromosomes)
    )
    assessment["introduced_duplications"] = duplications
    (out / "final_assembly_assessment.json").write_text(json.dumps(assessment, indent=2) + "\n")
    (out / "final_assembly_ends.tsv").write_text("\n".join(end_tsv_lines(assessment)) + "\n")
    return assessment


def source_records(path, ids):
    """Use seqkit to fetch requested records from FASTA or FASTQ without indexing all reads."""
    with tempfile.TemporaryDirectory() as work:
        keys, fasta = Path(work) / "keys", Path(work) / "source.fasta"
        keys.write_text("\n".join(sorted(ids)) + "\n")
        with subprocess.Popen(["seqkit", "grep", "-f", keys, path], stdout=subprocess.PIPE) as grep:
            with fasta.open("w") as output:
                subprocess.run(["seqkit", "fq2fa"], stdin=grep.stdout, stdout=output, check=True)
            if grep.wait():
                raise subprocess.CalledProcessError(grep.returncode, grep.args)
        records = dict(read_fasta(fasta))
        if ids - records.keys():
            raise ValueError(f"Missing source records: {sorted(ids - records.keys())}")
        return records


def trace_recipe(recipe_path, fasta, sources, evidence_sources, out, finish_agp=None):
    """Bind reviewed recipe slices to the exact FASTA emitted by gfapdefinisher."""
    recipe = json.loads(recipe_path.read_text())
    required = defaultdict(set)
    for chrom in recipe["chromosomes"]:
        for part in chrom["parts"]:
            if "source" in part:
                required[part["source"]].add(part["record"])
    sequences = {key: source_records(sources[key], ids) for key, ids in required.items()}
    result = dict(read_fasta(fasta))
    objects = {}
    gap_bp = recipe["gap_bp"]
    rdna_intervals = set()
    if finish_agp:
        with finish_agp.open() as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                columns = line.rstrip("\n").split("\t")
                if columns[4] in ("N", "U") and columns[6:9] == ["repeat", "yes", "rna_tangle"]:
                    rdna_intervals.add((columns[0], int(columns[1]) - 1, int(columns[2])))
    for chrom in recipe["chromosomes"]:
        name = chrom["name"]
        pieces = []
        parts = []
        offset = 0
        for piece in chrom["parts"]:
            source_length = 0
            if "gap" in piece:
                seq, start = "N" * gap_bp, 0
            else:
                seq = sequences[piece["source"]][piece["record"]].upper()
                source_length = len(seq)
                if piece.get("strand", "+") == "-":
                    seq = seq.translate(COMPLEMENT)[::-1]
                start = piece.get("start", 0)
                seq = seq[start:piece.get("end", len(seq))]
            pos = 0
            for match in GAP.finditer(seq):
                left, right = match.span()
                if left > pos:
                    offset = append_source(parts, pieces, piece, seq[pos:left], start + pos, offset)
                if not (parts and "gap" in parts[-1] and left == 0):
                    kind = piece.get("gap", "source_gap")
                    if piece.get("source") == "finish":
                        a, b = start + left, start + right
                        if piece.get("strand") == "-":
                            a, b = source_length - b, source_length - a
                        if (piece["record"], a, b) in rdna_intervals:
                            kind = "rdna"
                    parts.append(dict(start=offset, end=offset + gap_bp, gap=kind))
                    pieces.append("N" * gap_bp)
                    offset += gap_bp
                pos = right
            if pos < len(seq):
                offset = append_source(parts, pieces, piece, seq[pos:], start + pos, offset)
        if "".join(pieces) != result[name]:
            raise ValueError(f"Recipe source coordinates fail to reconstruct {name}")
        objects[name] = {"parts": parts,
                         "caps": {side: chrom[f"cap_{side}"] for side in ("5p", "3p") if chrom.get(f"cap_{side}")}}
    out.write_text(json.dumps({
        "version": 1, "coordinate_system": "zero-based half-open in the oriented source",
        "fasta_sha256": sha256(fasta), "recipe_sha256": sha256(recipe_path),
        "sources": {key: sha256(path) for key, path in sorted(evidence_sources.items()) if path is not None},
        "objects": objects,
    }, indent=2) + "\n")


def append_source(parts, pieces, part, seq, start, offset):
    stop = offset + len(seq)
    parts.append(dict(start=offset, end=stop, source=part["source"], record=part["record"],
                      strand=part.get("strand", "+"), source_start=start, source_end=start + len(seq)))
    pieces.append(seq)
    return stop


def graph_args(command, **values):
    for name, value in values.items():
        if value is not None:
            command.extend(("--" + name.replace("_", "-"), value))
    subprocess.run(command, check=True)


def load_typed_ends(path, sources):
    if not path.is_file():
        return {}
    document = json.loads(path.read_text())
    if document["version"] != 1:
        raise ValueError("Unsupported graph end candidate format")
    for name, source in sources.items():
        if source and document["sources"].get(name, {}).get("sha256") != sha256(source):
            raise ValueError(f"Graph end candidate digest does not match {name}")
    ends = {}
    candidates = {}
    for end in document["ends"]:
        end_id = end["end_id"]
        if end_id in ends:
            raise ValueError(f"Duplicate graph end: {end_id}")
        ends[end_id] = end
        for candidate in end["candidates"]:
            candidate_id = candidate["candidate_id"]
            if candidate_id in candidates or candidate_id != f"{end_id}>{candidate['distal_port']}":
                raise ValueError(f"Invalid or duplicate graph candidate: {candidate_id}")
            candidates[candidate_id] = candidate
    for candidate in candidates.values():
        if set(candidate["competing_candidate_ids"]) - candidates.keys():
            raise ValueError(f"Unknown competing graph candidate for {candidate['candidate_id']}")
    return ends


def retain_reference_records(reference, reviewed, plan, work):
    """Add untouched reference records outside the reviewed recipe to the accepted layout."""
    layout = json.loads(plan.read_text())
    retained = {name: seq for name, seq in read_fasta(reference) if name not in layout["objects"]}
    if not retained:
        return reviewed, plan
    reference_digest = sha256(reference)
    assembly = work / "reviewed_with_reference.fa"
    shutil.copyfile(reviewed, assembly)
    with assembly.open("a") as handle:
        for name, seq in retained.items():
            handle.write(f">{name}\n")
            for start in range(0, len(seq), 60):
                handle.write(seq[start:start + 60] + "\n")
    layout["objects"].update(reference_layout(retained, reference_digest)["objects"])
    layout["sources"]["reference"] = reference_digest
    layout["reviewed_fasta_sha256"] = layout["fasta_sha256"]
    layout["fasta_sha256"] = sha256(assembly)
    updated_plan = work / "reviewed_with_reference_plan.json"
    updated_plan.write_text(json.dumps(layout, indent=2) + "\n")
    return assembly, updated_plan


def select_approved_ends(reference, reviewed, plan, edit_plan, chromosomes, window, work):
    """Build the delivery from the reference and the approved terminal slices only."""
    ref_records, review_records = dict(read_fasta(reference)), dict(read_fasta(reviewed))
    layout = json.loads(plan.read_text())
    ref_layout = reference_layout(ref_records, edit_plan["reference_sha256"])
    approval_rows = edit_plan["graph_closure_approvals"]
    by_end = {(row["record"], row["side"]): row for row in approval_rows}
    selected_objects = {}
    output = work / "approved_ends.fa"
    with output.open("w") as fasta:
        for record, sequence in ref_records.items():
            review = review_records.get(record, "")
            approved = {}
            if record in chromosomes:
                for side, tip in (("5p", slice(0, window)), ("3p", slice(-window, None))):
                    result = by_end.get((record, side))
                    if result and result["status"] == "accepted":
                        approved[side] = result["splice"]
                    elif not result and review and sequence[tip].upper() != review[tip].upper():
                        approval_rows.append({"record": record, "side": side, "end_id": "", "port": "",
                                              "status": "withheld", "reason": "recipe_end_not_approved"})
            left, right = approved.get("5p"), approved.get("3p")
            start = left["reference"][1] if left else 0
            end = right["reference"][0] if right else len(sequence)
            if left and right and (left["inward_anchor"][1] > end or right["inward_anchor"][0] < start
                                   or left["reviewed"][1] > right["reviewed"][0]):
                raise ValueError(f"Approved splices overlap or remove an inward anchor on {record}")

            reference_obj = ref_layout["objects"][record]
            review_obj = layout["objects"].get(record, {})
            spans = [(sequence, reference_obj, start, end)]
            if left:
                spans.insert(0, (review, review_obj, *left["reviewed"]))
            if right:
                spans.append((review, review_obj, *right["reviewed"]))
            selected = "".join(seq[a:b] for seq, _, a, b in spans)
            parts, offset = [], 0
            for _, obj, a, b in spans:
                offset = append_layout_slice(parts, obj, a, b, offset)
            if offset != len(selected):
                raise ValueError(f"Selected graph components do not span {record}")
            caps = {side: review_obj["caps"][side] for side in approved}
            selected_objects[record] = {"parts": parts, "caps": caps}
            fasta.write(f">{record}\n")
            for a in range(0, len(selected), 60):
                fasta.write(selected[a:a + 60] + "\n")
    layout["objects"] = selected_objects
    layout["sources"].update(ref_layout["sources"])
    layout["reviewed_fasta_sha256"] = layout["fasta_sha256"]
    layout["fasta_sha256"] = sha256(output)
    edit_plan["delivery_sha256"] = layout["fasta_sha256"]
    selected_plan = work / "approved_ends_plan.json"
    selected_plan.write_text(json.dumps(layout, indent=2) + "\n")
    return output, selected_plan


def run_finishing(args, out):
    evidence = out / "evidence"
    evidence.mkdir()
    with tempfile.TemporaryDirectory(dir=out) as workspace:
        graphs = {}
        for label, path in (("primary", args.gfa), ("raw", args.raw_gfa)):
            if path:
                target = Path(workspace) / f"{label}.fa"
                export_graph(path, target)
                graphs[label] = target
        placements, config, phase_families = families_on_graph(
            args.end_archive, {**graphs, "curated": args.curated}, evidence, args.threads,
        )
        fields = ("cluster_id source record strand start end target_bp consensus_start consensus_end matches alignment_bp mapq "
                  "family_molecules patterns").split()
        write_rows(evidence / "family_placements.tsv", fields, sorted(placements, key=lambda hit: tuple(hit[f] for f in fields)))
        phase_evidence = evidence / "phased_end_evidence.json"
        phase_evidence.write_text(json.dumps({
            "version": 1,
            "coordinate_system": "zero-based half-open on forward sequences",
            "graph_sha256": {label: sha256(path) for label, path in (("primary", args.gfa), ("raw", args.raw_gfa)) if path},
            "families": phase_families,
            "consensus_placements": sorted(
                (hit for hit in placements if hit["source"] in graphs),
                key=lambda hit: tuple(hit[field] for field in fields),
            ),
        }, sort_keys=True, indent=2) + "\n")

        graph = out / "graph"
        # Whole-genome ONT alignment belongs upstream; reads are passed on for sequence lookup only.
        finish_help = subprocess.run([args.gfapdefinisher, "finish", "--help"], check=True, text=True,
                                     stdout=subprocess.PIPE).stdout
        options = set(re.findall(r"(?<!\S)--[a-z][a-z-]+(?=[\s=,]|$)", finish_help))
        native_phase = "--end-evidence" in options
        raw_gfa = args.raw_gfa if native_phase and "--raw-gfa" in options else None
        raw_ont_paf = args.raw_ont_paf
        if raw_ont_paf and not (raw_gfa and "--raw-ont-paf" in options):
            raise ValueError("A precomputed raw ONT PAF requires a gfapdefinisher with --raw-ont-paf support")
        graph_args([args.gfapdefinisher, "finish", "--nominate-super"], gfa=args.gfa, tiara=args.tiara,
                   barrnap=args.barrnap, ont_paf=args.ont_paf, ont_reads=args.ont_reads, out_dir=graph,
                   end_evidence=phase_evidence if native_phase else None, raw_gfa=raw_gfa, raw_ont_paf=raw_ont_paf)
        scaffolds = graph / "scaffolds.fasta"
        typed_path = graph / "end_candidates.json"
        typed_ends = load_typed_ends(typed_path, {
            "primary_gfa": args.gfa, "reference_fasta": scaffolds, "raw_gfa": raw_gfa, "ont_paf": args.ont_paf,
            "raw_ont_paf": raw_ont_paf, "end_evidence": phase_evidence if native_phase else None,
        })
        scaffold_paf = evidence / "scaffolds_to_curated.paf"
        align(args.curated, scaffolds, scaffold_paf, "asm20", args.threads)
        graph_proposals_path = evidence / "graph_end_proposals.tsv"
        candidates = report_candidates(graph / "end_catalog.tsv", placements, scaffold_paf, config, graph_proposals_path)

        chromosomes = set(args.chromosomes.split(","))
        work = Path(workspace)
        recipe, closure_path, patch_path = args.recipe, args.graph_approvals, args.hifi_patch_approvals
        reviewed, plan, auto = None, None, None
        sources = dict(primary=args.gfa, raw=args.raw_gfa, finish=scaffolds,
                       reference=args.curated, ont=args.ont_reads, hifi=args.hifi_reads)
        finish_agp = graph / "scaffolds.agp"
        if args.auto_approve:
            policy = auto_approve.load_policy(args.auto_approve_policy)
            auto = {"policy_sha256": sha256(args.auto_approve_policy), "decisions": []}
            if not recipe and finish_agp.is_file():
                recipe, reviewed = auto_recipe(args, scaffolds, finish_agp, scaffold_paf, chromosomes, policy,
                                               work, auto["decisions"])
            auto["recipe"] = "supplied" if args.recipe else ("generated" if recipe else "none")
        if recipe:
            plan = work / "assembly_plan.json"
            if reviewed is None:
                reviewed = work / "reviewed.fa"
                graph_args([args.gfapdefinisher, "curate"], recipe=recipe, reference=args.curated, gfa=args.gfa,
                           raw_gfa=args.raw_gfa, scaffolds=scaffolds, ont_reads=args.ont_reads,
                           hifi_reads=args.hifi_reads, out=reviewed)
            trace_recipe(recipe, reviewed, {**sources, **graphs}, dict(sources, finish_agp=finish_agp),
                         plan, finish_agp)
        if auto is not None and recipe and not closure_path:
            closure_path = work / "graph_closure_approvals.json"
            reference_records = dict(read_fasta(args.curated))
            proposals = graph_proposals({name: len(seq) for name, seq in reference_records.items()},
                                        rows(graph_proposals_path))
            closures, decisions = auto_approve.closure_approvals(
                proposals, typed_ends, json.loads(plan.read_text()), reference_records, dict(read_fasta(reviewed)),
                chromosomes, policy)
            closure_path.write_text(json.dumps(auto_approve.closure_document(closures, args.curated, args.gfa, recipe),
                                               indent=2) + "\n")
            auto["decisions"] += decisions
        if auto is not None and not patch_path and args.bam_evidence:
            patch_path = work / "hifi_patch_approvals.json"
            document, decisions = auto_approve.patch_approvals(args.curated, args.bam_evidence, args.gap_patches)
            patch_path.write_text(json.dumps(document, indent=2) + "\n")
            auto["decisions"] += decisions
        edit_plan_path = evidence / "curation_edit_plan.json"
        base = decide(args.curated, rows(graph_proposals_path), args.bam_evidence, reviewed, recipe, edit_plan_path,
                      nuclear_chromosomes=chromosomes, closure_approvals=closure_path,
                      graph_sha256=sha256(args.gfa), closure_layout=plan, typed_ends=typed_ends)
        edit_plan = json.loads(edit_plan_path.read_text())
        if closure_path:
            base, plan = select_approved_ends(args.curated, reviewed, plan, edit_plan, chromosomes,
                                              config["reference_end_window_bp"], work)
        elif reviewed:
            base, plan = retain_reference_records(args.curated, reviewed, plan, work)
        superseded = {p["evidence"]["card_id"] for p in edit_plan["proposals"]
                      if p["id"].startswith("bam:patches_manifest.tsv:") and p["decision"] == "superseded"}
        assembly, plan, patches = apply_approved_patches(
            args.curated, base, plan, args.bam_evidence, args.gap_patches, patch_path,
            work, evidence, blocked=superseded,
        )
        # Card edits that need no new sequence follow the approved patches, and reads fill only what is left untouched.
        gap_edits = []
        if auto is not None and args.bam_evidence:
            card_blocked = {p["evidence"]["card_id"] for p in edit_plan["proposals"]
                            if p["source"] == "bam" and p["decision"] == "superseded" and p["evidence"].get("card_id")}
            assembly, plan, gap_edits = apply_gap_edits(args.curated, assembly, plan, args.bam_evidence, policy,
                                                        card_blocked, work, evidence)
            auto["decisions"] += [{"item": "gap_edit", "id": edit["id"],
                                   "decision": "approved" if edit["status"] == "applied" else "withheld",
                                   "reason": edit["reason"]} for edit in gap_edits]
        fallbacks = []
        if auto is not None and args.bam_evidence:
            assembly, plan, fallbacks = apply_read_fallbacks(
                args.curated, assembly, plan, args.bam_evidence, args.walker_extensions, args.rdna_cassettes,
                edit_plan["graph_closure_approvals"], chromosomes, args.telomere.upper(), policy, work, evidence, args.threads)
            auto["decisions"] += [{"item": "read_fallback", "id": fill["id"], "decision": fill["status"],
                                   "reason": fill["reason"]} for fill in fallbacks]
        if patches or gap_edits or fallbacks or (reviewed and base != reviewed):
            edit_plan["delivery_sha256"] = sha256(assembly)
            edit_plan["hifi_gap_patches"] = patches
            if gap_edits:
                edit_plan["gap_edits"] = gap_edits
            if fallbacks:
                edit_plan["read_fallbacks"] = fallbacks
            by_fill = {fill["id"]: fill for fill in fallbacks}
            by_gap = {patch["gap_id"]: patch for patch in patches}
            by_card = {edit["id"]: edit for edit in gap_edits}
            for proposal in edit_plan["proposals"]:
                edit = by_card.get(proposal["evidence"].get("card_id")) if proposal["source"] == "bam" else None
                if edit and proposal["decision"] != "superseded" and proposal["kind"] in (edit["card_action"], edit["action"]):
                    proposal["decision"] = "accepted" if edit["status"] == "applied" else "withheld"
                    proposal["reason"] = edit["reason"]
                    continue
                if fill := by_fill.get(proposal["id"]):
                    proposal["decision"] = "accepted" if fill["status"] == "applied" else fill["status"]
                    proposal["reason"] = fill["reason"]
                    continue
                if (not proposal["id"].startswith("bam:patches_manifest.tsv:") or proposal["kind"] != "PATCH_GAP_INSERTION"
                        or proposal["decision"] == "superseded"):
                    continue
                patch = by_gap.get(proposal["evidence"]["card_id"])
                if patch:
                    proposal["reason"] = patch["reason"]
                    if patch["status"] == "applied":
                        proposal["decision"] = "accepted"
                    elif patch["status"] == "already_present":
                        proposal["decision"] = "already_present"
            edit_plan_path.write_text(json.dumps(edit_plan, sort_keys=True, indent=2) + "\n")
        if closure_path:
            shutil.copyfile(closure_path, evidence / "graph_closure_approvals.json")
        if patch_path:
            shutil.copyfile(patch_path, evidence / "hifi_patch_approvals.json")
        if auto is not None:
            if recipe and not args.recipe:
                shutil.copyfile(recipe, evidence / "auto_recipe.json")
            write_rows(evidence / "auto_approval_decisions.tsv", ["item", "id", "decision", "reason"],
                       auto.pop("decisions"))
            outcomes = edit_plan["graph_closure_approvals"]
            auto.update(closures_accepted=sum(row["status"] == "accepted" for row in outcomes),
                        closures_withheld=sum(row["status"] != "accepted" for row in outcomes),
                        patches_applied=sum(patch["status"] == "applied" for patch in patches),
                        gap_edits_applied=sum(edit["status"] == "applied" for edit in gap_edits),
                        read_fallbacks_applied=sum(fill["status"] == "applied" for fill in fallbacks))
        if args.bam_evidence:
            read_evidence = evidence / "bam_resolvers"
            read_evidence.mkdir()
            for artifact in args.bam_evidence:
                shutil.copyfile(artifact, read_evidence / artifact.name)
        # Discovery mode has nothing approved to deliver: review the reference ends, publish evidence only.
        mode = delivery_mode(args)
        delivery = work / "assembly" if mode == "discovery" else out / "assembly"
        package(assembly, delivery, chromosomes, args.telomere.upper(), 3, recipe, plan,
                reviewed_base=reviewed if assembly != reviewed else None)
        if mode != "discovery" and (mitochondrial := delivery / "mitochondrial.fasta").is_file():
            edit_plan = json.loads(edit_plan_path.read_text())
            edit_plan["combined_assembly_sha256"] = edit_plan["delivery_sha256"]
            edit_plan["delivery_sha256"] = sha256(delivery / "assembly.fasta")
            edit_plan["mitochondrial_fasta_sha256"] = sha256(mitochondrial)
            edit_plan_path.write_text(json.dumps(edit_plan, sort_keys=True, indent=2) + "\n")
        report_delivery(delivery, candidates, placements, config, recipe,
                        closure_outcomes(json.loads(edit_plan_path.read_text())),
                        evidence / "curated_end_review.tsv")
        if mode != "discovery":
            duplications = audit_duplications(
                args.curated, delivered_fasta(delivery), delivery / "assembly_plan.json", edit_plan_path, chromosomes,
                args.telomere.upper(), load_audit_settings(args.audit_policy), args.threads, evidence,
                finish_agp if finish_agp.is_file() else None)
            assess_delivery(delivery, chromosomes, args.telomere.upper(), 3, evidence, duplications)
        inputs = dict(curated=args.curated, gfa=args.gfa, raw_gfa=args.raw_gfa, recipe=recipe,
                      tiara=args.tiara, barrnap=args.barrnap, ont_paf=args.ont_paf, raw_ont_paf=raw_ont_paf,
                      end_candidates=typed_path if typed_path.is_file() else None,
                      ont_reads=args.ont_reads, hifi_reads=args.hifi_reads, hifi_patch_approvals=patch_path,
                      graph_approvals=closure_path)
        (out / "inputs.json").write_text(json.dumps({
            "mode": mode,
            **({"auto": auto} if auto is not None else {}),
            "native_phase_evidence": native_phase,
            "sha256": {key: sha256(path) for key, path in inputs.items() if path is not None},
            "end_archive_sha256": {name: sha256(args.end_archive / name) for name in ARCHIVE_FILES},
            "bam_evidence_sha256": {path.name: sha256(path) for path in sorted(args.bam_evidence)},
        }, indent=2) + "\n")


def auto_recipe(args, scaffolds, finish_agp, scaffold_paf, chromosomes, policy, work, decisions):
    """Draft a finish-scaffold recipe and replay it; drop chromosomes that curate rejects."""
    recipe, reasons = auto_approve.build_recipe(scaffolds, finish_agp, paf_rows(scaffold_paf), args.curated, args.gfa,
                                                chromosomes, args.telomere.upper(), policy)
    path, reviewed = work / "auto_recipe.json", work / "reviewed.fa"
    while recipe["chromosomes"]:
        path.write_text(json.dumps(recipe, indent=2) + "\n")
        result = subprocess.run([args.gfapdefinisher, "curate", "--recipe", path, "--gfa", args.gfa,
                                 "--scaffolds", scaffolds, "--out", reviewed], text=True, capture_output=True)
        if result.returncode == 0:
            recipe["expected_sha256"] = sha256(reviewed)
            path.write_text(json.dumps(recipe, indent=2) + "\n")
            break
        failed = auto_approve.curate_failure_record(recipe, result.stderr)
        if failed is None:
            raise RuntimeError(f"gfapdefinisher curate rejected the generated recipe: {result.stderr.strip()}")
        reasons[failed] = "curate_rejected:" + result.stderr.strip().splitlines()[-1].removeprefix("Curation failed: ")
        recipe["chromosomes"] = [entry for entry in recipe["chromosomes"] if entry["name"] != failed]
    included = {entry["name"] for entry in recipe["chromosomes"]}
    for record in sorted(chromosomes):
        decisions.append({"item": "recipe_chromosome", "id": record,
                          "decision": "included" if record in included else "excluded",
                          "reason": reasons.get(record, "not_in_curated_reference")})
    return (path, reviewed) if included else (None, None)


def delivery_mode(args):
    """Name what the run delivers; discovery runs carry no approval or reviewed recipe to apply."""
    if args.auto_approve:
        return "auto_approved"
    if args.graph_approvals:
        return "approved_ends"
    if args.recipe:
        return "reviewed_replay"
    if args.hifi_patch_approvals:
        return "approved_patches"
    return "discovery"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("curated", "gfa", "end-archive", "outdir"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("raw-gfa", "ont-reads", "ont-paf", "raw-ont-paf", "hifi-reads", "tiara", "barrnap", "recipe"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--telomere", default="TTAGGC")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--gfapdefinisher", default="gfapdefinisher")
    parser.add_argument("--bam-evidence", type=Path, nargs="+", default=[])
    parser.add_argument("--gap-patches", type=Path)
    parser.add_argument("--walker-extensions", type=Path, help="Telomere walker extension FASTA directory")
    parser.add_argument("--rdna-cassettes", type=Path, help="rDNA cassette resolver FASTA directory")
    parser.add_argument("--hifi-patch-approvals", type=Path)
    parser.add_argument("--graph-approvals", type=Path)
    parser.add_argument("--auto-approve", action="store_true",
                        help="Draft the missing recipe and approvals from the evidence and deliver in one pass")
    parser.add_argument("--auto-approve-policy", type=Path)
    parser.add_argument("--audit-policy", type=Path, required=True,
                        help="Policy JSON holding the duplication_audit thresholds")
    args = parser.parse_args()
    if args.outdir.exists():
        parser.error(f"Output already exists: {args.outdir}")
    if args.graph_approvals and not args.recipe:
        parser.error("--graph-approvals requires --recipe")
    if args.auto_approve and not args.auto_approve_policy:
        parser.error("--auto-approve requires --auto-approve-policy")
    if args.raw_ont_paf and not args.raw_gfa:
        parser.error("--raw-ont-paf requires --raw-gfa")
    if args.threads < 1 or not re.fullmatch("[ACGT]+", args.telomere.upper()):
        parser.error("Supply positive threads and a DNA telomere motif")
    args.outdir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.outdir.parent) as tmp:
        out = Path(tmp) / "results"
        out.mkdir()
        run_finishing(args, out)
        out.rename(args.outdir)


if __name__ == "__main__":
    main()
