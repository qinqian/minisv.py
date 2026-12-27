"""F05: repeat-aware parental readability review for existing F04 insertions.

Only a completed repeat review may resolve specific F04 flags. Preserve
the strict decision and all molecule-level evidence for audit.
"""
from .trio_insertion import assembly_paths, review_insertion
from .trio_parent_placement import (
    FLANK,
    JUNCTION_FLANK,
    _placements,
    _sequence,
    unique_reads,
)
from .trio_phase_review import COVERAGE, _with_phase_evidence
from .trio_repeat_alleles import (
    Competition,
    Hold,
    ambiguity,
    compare,
    dist,
    joint,
    molecule_id,
    require,
    shifts,
)

DUPLICATE = "POSSIBLE_LOCAL_DUPLICATE"
SHIFTED = "SHIFTED_PARENT_SUPPORT"


class _MembershipMismatch(Hold):
    """Only a missing subset of F03 child molecules merits an edge check."""


def _local_model(e, events, haplotypes, ins, names):
    a = e["start"]
    events = list(events)
    candidates = [
        f
        for f in events
        if f.get("sample") == e["sample"]
        and f.get("chrom") == e["chrom"]
        and f.get("type") == "INS"
        and f.get("delta") == len(ins)
        and isinstance(f.get("start"), int)
        and isinstance(f.get("end"), int)
        and f["start"] <= a < f["end"]
    ]
    require(len(candidates) == 1, "no_unique_local_record")
    f = candidates[0]
    left, right = f["start"], f["end"]
    require(
        e.get("family_id")
        and f.get("family_id", e["family_id"]) == e["family_id"]
        and not f.get("audit_flags")
        and not f.get("same_sequence_siblings"),
        "local_veto",
    )
    require(
        not any(
            other.get("sample") != e["sample"]
            and other.get("chrom") == e["chrom"]
            and other.get("start") == left
            and other.get("end") == right
            and other.get("child_sequence") == f.get("child_sequence")
            for other in events
        ),
        "shared_sibling_allele",
    )
    require(0 <= left < a < right and right - left <= 10000, "invalid_local_interval")
    require(
        f.get("basis") == "PARENT_ALLELE" and f.get("event_id"),
        "missing_local_identity",
    )
    evidence = (f.get("evidence") or {}).get("0.08") or {}
    require(evidence.get("incomplete_parents") == [], "incomplete_parent_genotype")
    if "local_recheck" in f:
        check = f["local_recheck"] or {}
        require(
            check.get("incomplete_parents") == []
            and check.get("status") == "RULE_PASS"
            and check.get("reasons") == [],
            "local_recheck_veto",
        )
    require(
        (evidence.get("status"), evidence.get("reasons"))
        in (("RULE_PASS", []), ("REVIEW", ["PARENT_TARGET_SUPPORT"])),
        "local_review_blocked",
    )
    novel = evidence.get("novel_read_names") or {}
    require(
        all(
            isinstance(novel.get(k), list)
            and all(isinstance(n, str) and n for n in novel[k])
            and len(set(novel[k])) == len(novel[k])
            for k in "CFM"
        ),
        "invalid_local_names",
    )
    if len(names) >= 3 and names < set(novel["C"]):
        raise _MembershipMismatch("different_molecules")
    require(set(novel["C"]) == names and len(names) >= 3, "different_molecules")
    require(
        bool(novel["F"] or novel["M"]) == (evidence["status"] == "REVIEW"),
        "inconsistent_local_support",
    )
    for role in "FM":
        shifts = e["parent_placement_check"][role]["shifted_names"]
        require(
            set(novel[role]) <= set(shifts)
            and (evidence.get("target_support") or {}).get(role) == len(novel[role]),
            "unexplained_local_parent_support",
        )
    paths, origins = assembly_paths(haplotypes, e["chrom"], left, right, a)
    require(
        paths
        and origins == e["assembly_projection"]
        and all(len(s) == right - left and at == a - left for s, at in paths.values()),
        "local_paths_unresolved",
    )
    model = Competition([s for s, _ in paths.values()], a - left, ins)
    matches = sorted(
        k
        for k, (s, at) in paths.items()
        if s[:at] + ins + s[at:] == f.get("child_sequence")
    )
    require(matches, "different_allele")
    require(
        model.hi - model.lo >= len(ins)
        and model.lo >= model.b - FLANK
        and model.hi <= model.b + FLANK,
        "repeat_boundary_unresolved",
    )
    return f, model, paths, matches


def _common_background(e, f, paths, matches, child, report):
    """Compare actual bases on the shared expanded interval, not just path IDs."""
    a, d = e["start"], e["delta"]
    window = a - FLANK
    left, right = max(window, f["start"]), min(a + FLANK, f["end"])
    local = slice(left - f["start"], right - f["start"])
    wide = slice(left - window, right - window)
    consensus = child["consensus"]["sequence"]
    shared = f["child_sequence"][local.start : local.stop + d]
    observed = consensus[wide.start : wide.stop + d]
    common = sorted(set(matches).intersection(child["matched_backgrounds"]))
    report.update(
        local_backgrounds=matches,
        consensus_backgrounds=sorted(child["matched_backgrounds"]),
        common_backgrounds=[],
        shared_bases=len(shared),
    )
    require(
        child.get("projected_offsets") == {k: FLANK for k in paths}
        and all(s[local] == e["parent_paths"][k][wide] for k, (s, _) in paths.items()),
        "background_projection_unresolved",
    )
    require(
        common and shared == observed and not set(shared) - set("ACGT"),
        "no_common_background",
    )
    report["common_backgrounds"] = common


def _inserted(read, left, right):
    pos = read.reference_start
    total = 0
    for op, n in read.cigartuples:
        if op == 1 and left <= pos <= right:
            total += n
        if op in (0, 2, 3, 7, 8):
            pos += n
    return total


def _check_windows(t, a, model, refs, alts, wide):
    h = JUNCTION_FLANK
    short = _sequence(t, a - h, a + h)
    require(short, "missing_junction")
    dr = min(dist(short, s[FLANK - h : FLANK + h]) for s in refs)
    da = min(dist(short, s[FLANK - h : FLANK + h + model.d]) for s in alts)
    require(dr <= 0.08 * 2 * h and da - dr >= 10, "junction_unresolved")
    if not wide and t.reference_start <= a - FLANK and t.reference_end >= a + FLANK:
        raise Hold("invalid_projection")
    start = a - model.b
    require(
        2 * _inserted(t, start + model.lo - h, start + model.hi + h) < model.d,
        "nearby_insertion",
    )


def _tract(t, a, model, shifted):
    """Keep the original ALT in competition even after matching outer flanks."""
    b = model.b
    left = a - b
    right = left + len(model.bg[0])
    raw = _sequence(t, left, right)
    large = _inserted(t, left, right) * 2 >= model.d
    if not raw:
        require(not shifted and not large, "partial_tract")
        return None
    dr = min(dist(raw, s) for s in model.bg)
    da = min(dist(raw, s) for s in model.alt)
    if not shifted and not large and da - dr >= 10:
        return None
    prefix = _sequence(t, left, a - FLANK) if left < a - FLANK else ""
    suffix = _sequence(t, a + FLANK, right) if right > a + FLANK else ""
    require(
        (left >= a - FLANK or prefix)
        and (right <= a + FLANK or suffix)
        and raw.startswith(prefix)
        and raw.endswith(suffix),
        "unresolved_flanks",
    )
    if shifted:
        require(prefix or suffix, "no_external_flank")
        spans = list(_placements(t, a, a, model.d))
        require(
            spans and all(left < lo <= hi < right for lo, hi in spans),
            "shift_outside_tract",
        )

    def conditioned(s):
        return (
            prefix + s[max(0, b - FLANK) : len(s) - max(0, right - a - FLANK)] + suffix
        )

    cr = min(dist(raw, conditioned(s)) for s in model.bg)
    ca = min(dist(raw, conditioned(s)) for s in model.alt)
    margin = min(da, ca) - min(dr, cr)
    require(margin >= 10 and (not shifted or ca - cr >= 10), "whole_tract_competition")
    return dict(
        name=t.query_name,
        ref=dr,
        alt=da,
        conditioned_ref=cr,
        conditioned_alt=ca,
        margin=margin,
    )


def _group(g, reads, negative, refs, alts):
    require(
        not set(g["flags"]) - {"STRAND_CONSENSUS_DISCORDANT"}, "phase_group_blocked"
    )
    linked = set(g["linked_names"])
    require(linked <= set(g["names"]) <= set(reads), "group_projection")
    votes = linked & negative
    require(
        len(votes) >= 5 and len(votes) * 5 >= 4 * len(linked), "insufficient_linkage"
    )
    ref = g["consensus"]["sequence"]
    variants = []
    for rev in (False, True):
        strand = g["strand_consensus"][str(rev)]
        require(strand and strand["sequence"] == ref, "strand_disagreement")
        require(sum(reads[n][0].is_reverse == rev for n in votes) >= 2, "single_strand")
        if strand["ambiguous_columns"]:
            observed = [
                reads[n][1] for n in g["names"] if reads[n][0].is_reverse == rev
            ]
            variants.extend(
                ambiguity(observed, ref, strand["ambiguous_columns"], refs, alts)
            )
    require(
        all(z["call"] == "REF" for z in variants),
        "structure_ambiguous",
    )
    return dict(
        hp=g["hp"], linked=len(linked), double_ref=len(votes), hypotheses=variants
    )


def _audit(e, bams, haplotypes, events, links, report, *, canonical_names=None):
    flags = set(e["audit_flags"])
    require(not flags - {COVERAGE, DUPLICATE, SHIFTED}, "strict_veto")
    phase = e.get("marker_assisted_review", {})
    require(phase.get("child_consensus", {}).get("passed"), "child_unconfirmed")
    require(
        not set(phase["audit_flags"])
        - flags
        - {
            "PHASE_PARENT_READABILITY_UNRESOLVED",
            "PHASE_PARENT_PLACEMENT_NOT_NEGATIVE",
        },
        "phase_veto",
    )
    a = e["start"]
    ins = e["child_sequence"][FLANK:-FLANK]
    refs = sorted(set(e["parent_paths"].values()))
    require(all(len(s) == 2 * FLANK for s in refs), "unequal_paths")
    alts = [r[:FLANK] + ins + r[FLANK:] for r in refs]
    names = set(phase["child_consensus"]["names"])
    membership = names if canonical_names is None else canonical_names
    f, model, paths, matches = _local_model(e, events, haplotypes, ins, membership)
    require(links == [f["event_id"]], "ambiguous_links")
    report.update(
        local_event=f["event_id"],
        shared=len(membership),
        groups={},
        tract=[],
        unresolved={},
    )
    _common_background(e, f, paths, matches, phase["child_consensus"], report)
    seen = set()
    for role in "CFM":
        reads = unique_reads(
            bams[role], e["chrom"], a - JUNCTION_FLANK, a + JUNCTION_FLANK
        )
        ids = {molecule_id(n) for n in reads}
        require(len(ids) == len(reads) and not seen & ids, "duplicate_molecule")
        seen.update(ids)
        if role == "C":
            require(names <= set(reads), "child_projection")
            support = []
            for n in names:
                t = reads[n]
                loc, pairs = model.score(t.query_sequence.upper())
                wide = _sequence(t, a - FLANK, a + FLANK)
                if (
                    loc == "ALT"
                    and len(pairs) >= 2
                    and wide
                    and compare(wide, refs, alts)[2] == "ALT"
                ):
                    support.append(n)
            require(
                len(support) >= 3 and len({reads[n].is_reverse for n in support}) == 2,
                "child_linkage",
            )
            report["supported_names"] = sorted(support)
            continue
        pc = e["parent_placement_check"][role]
        shifted = set(pc["shifted_names"])
        require(
            pc["status"] == ("MATCH" if shifted else "NEGATIVE")
            and shifted <= set(reads)
            and all(
                pc[k] == [] for k in ("full_names", "short_names", "unresolved_names")
            ),
            "parent_veto",
        )
        attempts = phase["parents"][role]["attempts"]
        require(
            len(attempts) == 1
            and attempts[0]["paths_covered"]
            and {g["hp"] for g in attempts[0]["groups"]} == {1, 2},
            "phase_block",
        )
        full = {}
        negative = set()
        for n, t in reads.items():
            wide = _sequence(t, a - FLANK, a + FLANK)
            if wide:
                full[n] = (t, wide)
            state = joint(model, t.query_sequence.upper(), wide, refs, alts)
            require(state != "ALT", "parent_alt")
            if state == "REF":
                negative.add(n)
            require(n not in shifted or state == "REF", "shift_unresolved")
            _check_windows(t, a, model, refs, alts, wide)
            record = _tract(t, a, model, n in shifted)
            if record:
                report["tract"].append(dict(role=role, **record))
        require(len(full) == phase["parents"][role]["depth"], "inconsistent_depth")
        report["unresolved"][role] = sorted(set(reads) - negative)
        report["groups"][role] = [
            _group(g, full, negative, refs, alts) for g in attempts[0]["groups"]
        ]


def _audit_shift(job, original, events, links, report):
    """Resolve window-edge membership at one fixed placement; require both audits."""
    call, _, bams, haplotypes, rate, _ = job
    ref, alt = original["reference_allele"], original["child_sequence"]
    offsets = shifts(ref, alt)
    require(
        offsets.start > 0 and offsets.stop <= len(ref), "repeat_boundary_unresolved"
    )
    i = offsets.start
    require(i < FLANK, "different_molecules")
    anchor = original["start"] - FLANK + i
    unit = alt[i : i + original["delta"]]
    normalized = dict(call, pos0=anchor - 1, ref=ref[i - 1], alt=ref[i - 1] + unit)
    report["normalized_start"] = anchor
    current = review_insertion((normalized, *job[1:]))
    require(
        current.get("assembly_projection") == original.get("assembly_projection")
        and current["parent_placement_check"] == original["parent_placement_check"],
        "normalization_changed_evidence",
    )
    # A reference-equivalent rotation need not be equivalent on an assembly.
    for path in original["parent_paths"].values():
        require(
            path[:i] + unit + path[i:]
            == path[:FLANK] + alt[FLANK:-FLANK] + path[FLANK:],
            "normalization_changed_background",
        )
    prior = original["marker_assisted_review"]["child_consensus"]
    current = _with_phase_evidence(current, bams, haplotypes, rate)
    child = current.get("marker_assisted_review", {}).get("child_consensus", {})
    require(
        child.get("passed") and set(prior["names"]) <= set(child["names"]),
        "normalization_changed_support",
    )
    normalized_report = {}
    _audit(current, bams, haplotypes, events, links, normalized_report)
    canonical = set(child["names"])
    _audit(original, bams, haplotypes, events, links, report, canonical_names=canonical)
    common = sorted(
        set(report["common_backgrounds"]) & set(normalized_report["common_backgrounds"])
    )
    require(common, "no_common_background")
    report.update(
        common_backgrounds=common,
        original_shared=len(prior["names"]),
        normalized_event_id=current["event_id"],
        normalized_child_names=child["names"],
        normalized_review=normalized_report,
    )


def review_f05(job, local_events=()):
    """Run F04, then resolve eligible short repeat insertions.

    The job is the six-item input to review_insertion. Provide family F03 records and
    compatible_local_event_ids to audit linked short insertions at rate 0.08.
    No intermediate event, BAM, or caller-supplied object is modified.
    """
    call, _, bams, haplotypes, rate, _ = job
    e = review_insertion(job)
    if (
        rate != 0.08
        or not 30 <= e["delta"] < 50
        or not {DUPLICATE, COVERAGE} <= set(e["audit_flags"])
    ):
        return e
    e = _with_phase_evidence(e, bams, haplotypes, rate)
    report = dict(status="HELD", policy="REPEAT_AWARE_RESCUE_V2")
    try:
        require(
            not call.get("audit_flags")
            and not call.get("same_sequence_siblings")
            and call.get("family_id", e["family_id"]) == e["family_id"],
            "upstream_veto",
        )
        events = list(local_events)
        links = call.get("compatible_local_event_ids") or []
        try:
            _audit(e, bams, haplotypes, events, links, report)
        except _MembershipMismatch:
            _audit_shift(job, e, events, links, report)
    except Hold as exc:
        report["reason"] = str(exc)
        return dict(e, repeat_review=report)
    report.update(
        status="RESCUED",
        reason="MATCHED_LOCAL_ALLELE_AND_MARKER_LINKED_PARENTAL_REF",
    )
    return dict(
        e,
        original_strict_tier=e["tier"],
        original_strict_flags=list(e["audit_flags"]),
        tier="HIGH_CONFIDENCE_CANDIDATE",
        audit_flags=[],
        evidence_route="REPEAT_AWARE_RESCUE",
        repeat_review=report,
    )
