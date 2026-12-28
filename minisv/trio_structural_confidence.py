"""Conservative candidate-tier gates; not a calibrated DNM probability model."""
from collections import defaultdict
from statistics import median

import pysam

from .trio_parent_topology import complete_junctions
from .trio_parent_topology import evidence as split_evidence
from .trio_parent_topology import review_parent_topology
from .trio_repeat_alleles import molecule_id
from .trio_structural import reciprocal_mates


def spans_context(read, start, end):
    """A run of M, = and X is continuous even across substitutions."""
    pos = read.reference_start
    left = pos
    for op, size in read.cigartuples or ():
        if op in (0, 7, 8):
            pos += size
            if left <= start and pos >= end:
                return True
        else:
            if op in (2, 3):
                pos += size
            left = pos
        if left > start:
            return False
    return False


def parent_haplotypes(bam, endpoint, allowed_names):
    chrom, boundary, _ = endpoint
    allowed_names = set(allowed_names)
    groups = defaultdict(lambda: {1: set(), 2: set()})
    with pysam.AlignmentFile(bam) as source:
        for read in source.fetch(chrom, max(0, boundary - 200), boundary + 200):
            if (
                read.query_name not in allowed_names
                or read.is_secondary
                or read.is_supplementary
                or read.is_duplicate
                or read.is_qcfail
                or not 20 <= read.mapping_quality < 255
                or not read.query_sequence
                or not read.has_tag("HP")
                or not read.has_tag("PS")
            ):
                continue
            # Require the reference allele to be aligned continuously through
            # the junction; a reference motif elsewhere in the read is insufficient.
            if not spans_context(read, boundary - 200, boundary + 200):
                continue
            hp = read.get_tag("HP")
            ps = read.get_tag("PS")
            if isinstance(hp, int) and hp in (1, 2) and isinstance(ps, int) and ps >= 0:
                groups[str(ps)][hp].add(read.query_name)
    for data in groups.values():
        ambiguous = data[1] & data[2]
        for names in data.values():
            names.difference_update(ambiguous)
    phases = {
        ps: {str(h): sorted(names) for h, names in data.items()}
        for ps, data in groups.items()
    }
    passed = any(all(len(data[h]) >= 3 for h in (1, 2)) for data in groups.values())
    return dict(passed=passed, phase_sets=phases)


def window_depth(bam, chrom, start, end):
    if start < 0:
        return None
    total = 0
    seen = set()
    with pysam.AlignmentFile(bam) as source:
        if chrom not in source.references or end > source.get_reference_length(chrom):
            return None
        for r in source.fetch(chrom, start, end):
            if (
                r.is_secondary
                or r.is_supplementary
                or r.is_duplicate
                or r.is_qcfail
                or not 30 <= r.mapping_quality < 255
                or not r.query_sequence
                or not r.query_name
                or r.is_unmapped
            ):
                continue
            ident = molecule_id(r.query_name)
            if ident in seen:
                return None
            seen.add(ident)
            total += sum(max(0, min(e, end) - max(s, start)) for s, e in r.get_blocks())
    return total / (end - start)


def duplication_dosage(event, bams):
    endpoints = event["junctions"][0]
    chrom = endpoints[0][0]
    start, end = sorted(ep[1] for ep in endpoints)
    if end - start < 1000:
        return dict(passed=False, reason="INTERVAL_TOO_SHORT_FOR_WINDOW_DOSAGE")
    inside = [
        (start + int((end - start) * f) - 100, start + int((end - start) * f) + 100)
        for f in (0.1, 0.3, 0.5, 0.7, 0.9)
    ]
    outside = [(start - d - 200, start - d) for d in (500, 1000, 1500)] + [
        (end + d, end + d + 200) for d in (500, 1000, 1500)
    ]
    rows = {}
    for role, bam in bams.items():
        a = [window_depth(bam, chrom, s, e) for s, e in inside]
        b = [window_depth(bam, chrom, s, e) for s, e in outside]
        valid = all(v is not None and v >= 10 for v in a + b)
        stable = valid and max(b) / min(b) <= 1.6 and max(a) / min(a) <= 1.6
        ratio = median(a) / median(b) if valid else None
        passed = bool(
            stable
            and ((1.25 <= ratio <= 1.8) if role == "C" else (0.8 <= ratio <= 1.2))
        )
        rows[role] = dict(inside=a, flanks=b, ratio=ratio, passed=passed)
    return dict(
        passed=all(r["passed"] for r in rows.values()),
        samples=rows,
        inside_windows=inside,
        flank_windows=outside,
    )


def assess(event, bams, policy="audit"):
    if policy not in ("audit", "strict_v1"):
        raise ValueError("Unknown structural_confidence_policy")
    flags = set(event["audit_flags"]) - {
        "STRUCTURAL_MODEL_VALIDATION_REQUIRED",
        "DUP_COPY_NUMBER_AND_DESTINATION_UNRESOLVED",
    }
    audit = dict(policy=policy, junctions=[])
    if not complete_junctions(event):
        flags.add("INCOMPLETE_JUNCTION_REVIEW")
    for evidence in event["junction_evidence"]:
        pair = evidence["endpoints"]
        support = evidence["support"]
        if any(row.get("unresolved_names") for row in support.values()):
            flags.add("UNRESOLVED_JUNCTION_READ")
        if any(support[r]["alt_names"] for r in "FM"):
            flags.add("PARENT_TARGET_JUNCTION")
        if any(
            min(len(set(ns)) for ns in support[r]["reference_names"]) < 10 for r in "FM"
        ):
            flags.add("PARENT_BREAKPOINT_CALLABILITY_UNRESOLVED")
        child = split_evidence(bams["C"], pair, support["C"])
        names = child["topology_names"]
        if not child["strong"]:
            flags.add("CHILD_SPLIT_TOPOLOGY_UNRESOLVED")
        parents = {
            r: [
                parent_haplotypes(bams[r], ep, support[r]["reference_names"][i])
                for i, ep in enumerate(pair)
            ]
            for r in ("F", "M")
        }
        if any(not p["passed"] for data in parents.values() for p in data):
            flags.add("PARENT_PHASED_CALLABILITY_UNRESOLVED")
        audit["junctions"].append(dict(split_names=names, parent_haplotypes=parents))
    if event["type"] == "DUP" and complete_junctions(event):
        audit["dosage"] = duplication_dosage(event, bams)
        if not audit["dosage"]["passed"]:
            flags.add("DUP_DOSAGE_UNRESOLVED")
    if event["type"] == "BND":
        audit["reciprocal_mates"] = reciprocal_mates(event)
        if not audit["reciprocal_mates"]:
            flags.add("BND_MATE_LINK_UNRESOLVED")

    parent_topology = review_parent_topology(event, bams)
    classification = parent_topology["classification"]
    if classification != "NO_PARENT_TARGET_SEQUENCE_OBSERVED":
        flags.add(classification)
    audit["parent_topology"] = parent_topology
    audit["eligible_high_confidence"] = not flags
    result = dict(event, structural_confidence=audit)
    if policy == "audit":
        flags.add("STRUCTURAL_MODEL_VALIDATION_REQUIRED")
    result["audit_flags"] = sorted(flags)
    result["tier"] = (
        "HIGH_CONFIDENCE_CANDIDATE"
        if not flags
        else "REVIEW_REQUIRED"
        if flags == {"STRUCTURAL_MODEL_VALIDATION_REQUIRED"}
        else "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    )
    return result
