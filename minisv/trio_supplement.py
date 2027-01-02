"""Optional evidence replay for native trios, after all ordinary review routes."""

import hashlib
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from .trio_finalize import locus_events, related
from .trio_insertion import _review_insertion, review_insertion
from .trio_linked import RATE, bilateral, linked, possibilities
from .trio_local import full_read_evidence
from .trio_multipath import _check_siblings, family_insertions
from .trio_repeat_alleles import Hold, molecule_id
from .trio_review import assign_tiers, review

HC = "HIGH_CONFIDENCE_CANDIDATE"
COVERAGE = "PARENT_ALLELE_COVERAGE_UNRESOLVED"
WINDOWS = tuple((n, n) for n in (1500, 2500, 3500, 4500, 6000)) + tuple(
    pair for n in (2000, 3000, 4000, 5000, 6000) for pair in ((1000, n), (n, 1000))
)


def _eligible(row):
    return (
        row["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        and row["audit_flags"] == [COVERAGE]
        and row["basis"] == "REFERENCE"
        and row["type"] == "INS"
        and 50 <= row["delta"] <= 50000
        and len(row["c3_event_ids"]) == 1
        and not row.get("representation_reviews")
        and not row.get("same_sequence_siblings")
        and not row.get("evidence_route")
    )


def _disjoint(coverage):
    for role in "FM":
        groups = [{molecule_id(n) for n in a["names"]} for a in coverage[role]]
        if (
            len(groups) != 2
            or min(map(len, groups)) < 3
            or not groups[0].isdisjoint(groups[1])
        ):
            return False
    return True


def _supplement_one(task):
    old, job = task
    if (
        job[4] != RATE
        or not _eligible(old)
        or job[0].get("same_sequence_siblings")
        or job[0].get("compatible_local_event_ids")
        or job[0].get("overlapping_local_loci")
        or job[0].get("retry_local_overlap")
        or review_insertion(job) != old
    ):
        return old
    # Each geometry replays the complete reviewer. Only coverage may differ.
    allowed = {
        "parent_readability_attempts",
        "parent_allele_coverage",
        "parent_readability_flank",
        "phase_inputs",
        "tier",
        "audit_flags",
    }
    passed = []
    for window in WINDOWS:
        row = _review_insertion(job, window)
        if row["tier"] != HC or row["audit_flags"]:
            if row["audit_flags"] != [COVERAGE]:
                return old
            continue
        if any(row.get(k) != old.get(k) for k in (row.keys() | old.keys()) - allowed):
            return old
        if _disjoint(row["parent_allele_coverage"]):
            passed.append(row)
    if len(passed) < 2:
        return old
    result = dict(
        passed[0],
        supplemental_review=dict(
            rule="PARENT_COVERAGE_WINDOWS_V1",
            original_records=[old],
            passing_windows=[r["parent_readability_attempts"][0] for r in passed],
        ),
    )
    result["parent_readability_window"] = result.pop("parent_readability_flank")
    return result


def supplement_insertions(rows, jobs, pool):
    by_id = defaultdict(list)
    for job in jobs:
        by_id[job[0].get("event_id")].append(job)
    sites = (
        family_insertions(job[0] for job in jobs)
        if len({job[0]["sample"] for job in jobs}) > 1
        else {}
    )
    pending = {}
    for i, row in enumerate(rows):
        if _eligible(row):
            if sites:
                try:
                    _check_siblings(row, sites, {})
                except Hold:
                    continue
            matches = by_id[row["c3_event_ids"][0]]
            if len(matches) == 1:
                pending[i] = (row, matches[0])
    changes = dict(
        zip(pending, pool.map(_supplement_one, pending.values()), strict=True)
    )
    return [changes.get(i, row) for i, row in enumerate(rows)]


def _ordinary_local(row):
    return (
        row["tier"] == HC
        and not row["audit_flags"]
        and row["basis"] == "PARENT_ALLELE"
        and row["type"] in ("INS", "DEL")
        and not any(
            row.get(k)
            for k in ("evidence_route", "origin_review", "same_sequence_siblings")
        )
    )


def _changed_length(originals, delta):
    return (
        abs(delta) >= 30
        and all(r["delta"] * delta > 0 for r in originals)
        and any(r["delta"] != delta for r in originals)
    )


def _propose(job):
    path, originals, reference = job
    old = originals[0]
    raw = Path(path).read_bytes()
    data = json.loads(raw)
    target = old["child_model"]
    paths = possibilities(data, target)
    if len(paths) < 2 or data["models"][target] != old["child_sequence"]:
        return None
    for role in "CFM":
        fresh = full_read_evidence(
            data["source_bams"][role],
            data["chrom"],
            data["start"],
            data["end"],
            data["models"],
            sample=data["family"][role]["sample"],
        )
        if fresh != data["full_reads"][role]:
            return None
    depth, sites = linked(data, old, reference)
    chosen, _, markers = bilateral(paths, sites, data["start"], data["end"])
    if chosen is None:
        return None
    c, p, other, q = chosen
    delta = len(data["models"][c]) - len(data["models"][p])
    if not _changed_length(originals, delta):
        return None
    valid = [
        t
        for t in data["transmissions"]
        if {t["paternal_child"]: t["father"], t["maternal_child"]: t["mother"]}
        == {c: p, other: q}
    ]
    if len(valid) != 1:
        return None
    # Restrict only the transmission. Review against all six original allele models.
    events = locus_events(
        dict(data, transmissions=valid),
        old["sample"],
        [RATE],
        30,
        str(path),
        hashlib.sha256(raw).hexdigest(),
    )["events"]
    if (
        len(events) != 1
        or events[0]["child_model"] != target
        or events[0]["delta"] != delta
    ):
        return None
    candidate = events[0]
    candidate["family_id"] = old["family_id"]
    checked, _ = review(data, [candidate], reference, data["source_bams"], RATE)
    (row,) = checked
    if (
        row.get("origin_review")
        or row["audit_flags"]
        or any(
            row[k] != v[k]
            for v in originals
            for k in (
                "type",
                "child_sequence",
                "flank_recheck",
                "parent_allele_coverage",
            )
        )
    ):
        return None
    row["supplemental_review"] = dict(
        rule="BILATERAL_LINKED_SNP_V1",
        original_records=originals,
        paths=paths,
        selected=chosen,
        informative_positions=markers,
        depth=depth,
    )
    return row


def _allele(row):
    return tuple(
        row[k] for k in ("family_id", "chrom", "start", "end", "child_sequence")
    )


def reassess(reviewed, local, caches, reference, c3, workers):
    siblings = defaultdict(set)
    for row in local:
        siblings[_allele(row)].add(row["sample"])
    groups = defaultdict(list)
    for row in reviewed:
        groups[row["sample"], row["trid"], row["child_model"]].append(row)
    jobs = [
        (caches[s, t], rows, reference)
        for (s, t, _), rows in groups.items()
        if all(map(_ordinary_local, rows)) and not siblings[_allele(rows[0])] - {s}
    ]
    if not jobs:
        return reviewed
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = [x for x in pool.map(_propose, jobs) if x]
    for row in pending:
        for rec in c3:
            if related(rec, row):
                if "C3_COMPATIBLE" not in row["branches"]:
                    row["branches"].append("C3_COMPATIBLE")
                row["c3_event_ids"].append(rec["event_id"])
                row["c3_record_ids"].extend(rec["record_ids"])
    assign_tiers(pending, sibling_events=local)
    used = {r["event_id"] for r in reviewed}
    replaced = set()
    accepted = []
    for row in pending:
        ids = {v["event_id"] for v in row["supplemental_review"]["original_records"]}
        if _ordinary_local(row) and row["event_id"] not in used - ids:
            replaced.update(ids)
            used.add(row["event_id"])
            accepted.append(row)
    return [r for r in reviewed if r["event_id"] not in replaced] + accepted
