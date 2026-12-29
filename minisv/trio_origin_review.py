"""Confirm one novel local SV without assigning its parent of origin."""

import hashlib
import json

import pysam

from .trio_finalize import _complete_parent, locus_events
from .trio_local import compare_locus, full_read_evidence
from .trio_parent_placement import unique_spanning
from .trio_repeat_alleles import molecule_id

FLAG = "ORIGIN_AMBIGUOUS"
ROUTE = "LOCAL_NOVEL_ALLELE_ORIGIN_UNRESOLVED"
RATE = 0.08
MIN_MOLECULES_PER_HP = 2


def evidence_key(event, audit):
    """Bind the raw-read audit to the reviewed family, allele and support."""
    keys = (
        "event_id",
        "sample",
        "family_id",
        "trid",
        "chrom",
        "start",
        "end",
        "child_model",
        "child_sequence",
        "parent_sequences",
        "delta",
        "type",
        "best_transmission_ties",
        "local_recheck",
        "flank_recheck",
        "parent_allele_coverage",
    )
    fields = [event.get(k) for k in keys]
    # An audit issued under the old one-molecule rule cannot authorize a
    # promotion when a saved family batch is tiered again.
    fields.extend(
        [
            audit.get("single_change_deltas"),
            audit.get("parent_phase"),
            MIN_MOLECULES_PER_HP,
        ]
    )
    return hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()


def eligible(event, rate):
    """Never relax a second veto or extend the rule to short indels."""
    return (
        rate == RATE
        and event.get("basis") == "PARENT_ALLELE"
        and event.get("origin_ambiguous") is True
        and set(event["audit_flags"]) == {FLAG}
        and event["chrom"].removeprefix("chr") in {str(i) for i in range(1, 23)}
        and event.get("type") in {"INS", "DEL"}
        and abs(event["delta"]) >= 50
        and not event.get("same_sequence_siblings")
        and bool(event.get("family_id"))
    )


def one_change(local, event, audit=None):
    """Require one best precursor and a consistent delta across all viable copies."""
    models = local["models"]
    target = event["child_sequence"]
    if any(s == target for k, s in models.items() if k.startswith(("F", "M"))):
        return False
    transmissions = local["transmissions"]
    if not transmissions:
        return False
    best = min(t["total_edit_distance"] for t in transmissions)
    roles, templates, deltas = set(), set(), set()
    for t in transmissions:
        changed = []
        for ck, pk in (("paternal_child", "father"), ("maternal_child", "mother")):
            child, parent = models[t[ck]], models[t[pk]]
            if child != parent:
                changed.append((child, parent, t[pk][0]))
        if len(changed) != 1 or changed[0][0] != target:
            if t["total_edit_distance"] == best:
                return False
            continue
        child, parent, role = changed[0]
        deltas.add(len(child) - len(parent))
        if t["total_edit_distance"] == best:
            roles.add(role)
            templates.add(parent)
    if audit is not None:
        audit["single_change_deltas"] = sorted(deltas)
    return roles == {"F", "M"} and len(templates) == 1 and deltas == {event["delta"]}


def _phase_counts(rows, role, flank_length):
    """Count independent compatible molecules within each PS and HP."""
    blocks = {}
    for read in rows:
        hp, ps = read["hp"], read["ps"]
        if not (
            isinstance(hp, int) and hp in (1, 2) and isinstance(ps, int) and ps >= 0
        ):
            continue
        distance = min(d for k, d in read["distances"].items() if k.startswith(role))
        if distance > RATE * max(1, read["length"] - flank_length):
            continue
        molecules = blocks.setdefault(str(ps), {"1": set(), "2": set()})
        molecules[str(hp)].add(molecule_id(read["name"]))
    return {
        ps: {hp: len(names) for hp, names in groups.items()}
        for ps, groups in blocks.items()
    }


def _read_checks(local, flank, event, audit):
    core = local["full_reads"]
    reasons = audit["reasons"]
    audit["parent_phase"] = {}
    for role in "FM":
        windows = {}
        audit["parent_phase"][role] = windows
        covered = []
        for label, rows, extra in (
            ("core", core[role], 0),
            ("flank", flank[role], 400),
        ):
            if len({r["reverse"] for r in rows}) < 2:
                reasons.append(role + "_ONE_STRAND")
            blocks = _phase_counts(rows, role, extra)
            windows[label] = blocks
            diploid = {
                ps
                for ps, counts in blocks.items()
                if min(counts.values()) >= MIN_MOLECULES_PER_HP
            }
            covered.append(diploid)
            if not diploid:
                reasons.append(f"{role}_{label.upper()}_PHASE_COVERAGE_UNRESOLVED")
        if all(covered) and not covered[0].intersection(covered[1]):
            reasons.append(role + "_NO_COMMON_DIPLOID_PHASE_SET")
    shared = set(event["local_recheck"]["novel_read_names"]["C"]).intersection(
        event["flank_recheck"]["C"]["specific_names"]
    )
    common = [r for r in flank["C"] if r["name"] in shared]
    if len(shared) < 3 or len({r["reverse"] for r in common}) < 2:
        reasons.append("SHARED_BIDIRECTIONAL_SUPPORT_LOW")
    if 5 * len(shared) < len(flank["C"]):
        reasons.append("CHILD_FRACTION_LT_20_PERCENT")
    other = {
        k
        for k, s in local["models"].items()
        if k.startswith("C") and s != event["child_sequence"]
    }
    n_other = sum(
        bool(other.intersection(r["best_models"]))
        and r["best_distance"] <= RATE * r["length"]
        and r["distances"][event["child_model"]] - r["best_distance"] >= 10
        for r in core["C"]
    )
    if n_other < 3:
        reasons.append("OTHER_CHILD_ALLELE_LOW")
    audit.update(common=sorted(shared), depth=len(flank["C"]), other=n_other)


def audit_origin(event, local, directory, reference, bams, strict_review):
    """Rebuild the models and both BAM windows; never trust cached support alone."""
    result = dict(
        status="HELD",
        origin="UNRESOLVED",
        reasons=[],
        event_id=event["event_id"],
        ties=event["best_transmission_ties"],
    )
    why = result["reasons"]
    if not directory:
        why.append("TRGT_SOURCE_UNAVAILABLE")
        return result
    chrom, left, right = event["chrom"], event["start"], event["end"]
    family = local["family"]
    try:
        fresh = compare_locus(
            directory,
            event["sample"],
            chrom,
            left,
            right,
            event["trid"],
            family["F"]["sample"],
            family["M"]["sample"],
        )
    except OSError:
        why.append("TRGT_SOURCE_UNAVAILABLE")
        return result
    except ValueError:
        # A stale index or changed genotype cannot validate the cached call.
        why.append("TRGT_SOURCE_INVALID")
        return result
    models = fresh["models"]
    if not all(
        _complete_parent(data["family"][r], r, data["models"])
        for data in (fresh, local)
        for r in "CFM"
    ):
        why.append("INCOMPLETE_DIPLOID_FAMILY")
        return result
    if models != local["models"]:
        why.append("NONUNIQUE_OR_CHANGED_ALLELE_EXPLANATION")
        return result
    if not one_change(fresh, event, result):
        if len(result.get("single_change_deltas", [])) > 1:
            why.append("COMPETING_SIGNED_DELTA")
        else:
            why.append("NONUNIQUE_OR_CHANGED_ALLELE_EXPLANATION")
            return result
    fresh["full_reads"] = {}
    for r in "CFM":
        with pysam.AlignmentFile(str(bams[r]), require_index=True) as bam:
            unresolved = {}
            reads = unique_spanning(
                bam.fetch(chrom, left, right), left, right, unresolved=unresolved
            )
            if unresolved or len({molecule_id(n) for n in reads}) != len(reads):
                why.append(r + "_UNRESOLVED_MOLECULE")
        fresh["full_reads"][r] = full_read_evidence(
            bams[r], chrom, left, right, models, sample=family[r]["sample"]
        )
    candidates = locus_events(fresh, event["sample"], [RATE], 50, "", "")["events"]
    keys = (
        "event_id",
        "type",
        "child_sequence",
        "child_model",
        "parent_sequences",
        "delta",
        "best_transmission_ties",
    )
    matches = [v for v in candidates if all(v[k] == event[k] for k in keys)]
    if len(matches) != 1:
        why.append("MODEL_CHANGED")
        return result
    (checked,), raw = strict_review(fresh, matches, reference, bams, RATE)
    if FLAG not in checked["audit_flags"]:
        why.append("ORIGIN_NOT_REPRODUCED")
    why.extend(set(checked["audit_flags"]) - {FLAG})
    for key in ("local_recheck", "flank_recheck", "parent_allele_coverage"):
        if checked[key] != event[key]:
            why.append("EVIDENCE_CHANGED")
    _read_checks(fresh, raw, checked, result)
    result["reasons"] = sorted(set(why))
    if not why:
        result["status"] = "PENDING_FAMILY"
        result["evidence_sha256"] = evidence_key(event, result)
    return result
