"""Sample-independent raw-BAM checks for sequence-based trio candidates."""
import hashlib
import json
from collections import Counter
from pathlib import Path

import pysam

from .trio_finalize import (
    INCOMPLETE_PARENT,
    catalog_interval,
    checked_reads,
    classify,
    locus_events,
)
from .trio_local import full_read_evidence, validate_bams, validate_family
from .trio_origin_review import FLAG, RATE, ROUTE, audit_origin, eligible, evidence_key
from .trio_repeat_alleles import molecule_id


def parent_allele_coverage(local, rate):
    """Count discriminating molecules once per distinct parental sequence."""
    result = {}
    for role in ("F", "M"):
        observations = checked_reads(local, role)
        unique = {}
        for key, seq in local["models"].items():
            if key.startswith(role):
                unique.setdefault(seq, []).append(key)
        result[role] = []
        for seq, keys in unique.items():
            key = keys[0]
            other = [
                k for k, s in local["models"].items() if k.startswith(role) and s != seq
            ]
            reads = [
                r
                for r in observations
                if r["distances"][key] / max(1, r["length"]) <= rate
                and (
                    not other
                    or min(r["distances"][k] for k in other) - r["distances"][key] >= 5
                )
            ]
            result[role].append(dict(models=keys, discriminating_reads=len(reads)))
    return result


def review(local, events, reference, bams, rate=0.08, *, trgt_directory=None):
    """Review raw evidence. Only assign_tiers can promote after sibling checks."""
    output, raw = _strict_review(local, events, reference, bams, rate)
    for event in output:
        # Re-review returns untiered evidence even if the input was promoted.
        event.pop("tier", None)
        if event.get("evidence_route") == ROUTE:
            event.pop("evidence_route")
            event.pop("original_strict_tier", None)
            event.pop("original_strict_flags", None)
        event.pop("origin_review", None)
        if eligible(event, rate):
            event["origin_review"] = audit_origin(
                event,
                local,
                trgt_directory or local.get("source_directory"),
                reference,
                bams,
                _strict_review,
            )
    return output, raw


def _strict_review(local, events, reference, bams, rate):
    """Recheck candidates against raw trio reads with 200 bp of flanking reference."""
    if not events:
        return [], {}
    chrom, start, end = catalog_interval(local)
    members = {r: local["family"][r]["sample"] for r in "CFM"}
    validate_family(members["C"], members["F"], members["M"])
    validate_bams(bams)
    if local["child"] != members["C"]:
        raise ValueError("Child sample mismatch")
    for event in events:
        if (
            event["sample"],
            event["trid"],
            event["chrom"],
            event["start"],
            event["end"],
        ) != (members["C"], local["trid"], chrom, start, end):
            raise ValueError("Event does not match the cached sample and locus")
        key = event["child_model"]
        if (
            not key.startswith("C")
            or local["models"].get(key) != event["child_sequence"]
        ):
            raise ValueError("Child model mismatch")
        if not event["parent_sequences"] or any(
            k[:1] not in ("F", "M")
            or local["models"].get(k) != seq
            or len(event["child_sequence"]) - len(seq) != event["delta"]
            for k, seq in event["parent_sequences"].items()
        ):
            raise ValueError("Parent model or allele delta mismatch")
    for role in members:
        if "source_bams" in local and not Path(bams[role]).samefile(
            local["source_bams"][role]
        ):
            raise ValueError(f"Cached BAM mismatch for {role}")
    if not Path(f"{reference}.fai").is_file():
        raise ValueError("Reference FASTA index required")
    with pysam.FastaFile(str(reference)) as ref:
        if chrom not in ref.references or end > ref.get_reference_length(chrom):
            raise ValueError("Locus outside reference")
        expected = local["family"]["C"].get("reference")
        if expected and ref.fetch(chrom, start - 1, end).upper() != expected:
            raise ValueError("Reference FASTA and VCF disagree")
        left = ref.fetch(chrom, max(0, start - 200), start).upper()
        right = ref.fetch(chrom, end, end + 200).upper()
    flank_length = len(left) + len(right)
    models = {k: left + s.upper() + right for k, s in local["models"].items()}
    raw = {
        role: full_read_evidence(
            bams[role], chrom, max(0, start - 200), end + 200, models, sample=sample
        )
        for role, sample in members.items()
    }
    coverage = parent_allele_coverage(local, rate)
    output = []
    for event in events:
        key = event["child_model"]
        supports = {}
        for role, reads in raw.items():
            target = [
                r
                for r in reads
                if r["distances"][key] == min(r["distances"].values())
                and r["distances"][key] / max(1, r["length"] - flank_length) <= rate
            ]
            specific = [
                r
                for r in target
                if min(v for k, v in r["distances"].items() if k.startswith(("F", "M")))
                - r["distances"][key]
                >= 10
            ]
            supports[role] = dict(
                depth=len(reads),
                target=len(target),
                specific=len(specific),
                target_names=[r["name"] for r in target],
                specific_names=[r["name"] for r in specific],
                strands=dict(
                    Counter("reverse" if r["reverse"] else "forward" for r in specific)
                ),
            )
        flags = list(event.get("audit_flags", []))
        # Never let CCS/subread aliases in a window count as independent depth.
        for window in (local["full_reads"], raw):
            if not event.get("origin_ambiguous") and any(
                len({molecule_id(r["name"]) for r in window[k]}) != len(window[k])
                for k in "CFM"
            ):
                flags.append("NONINDEPENDENT_MOLECULES")
                break
        initial = classify(
            local,
            key,
            event["delta"],
            rate,
            minimum=event.get("minimum_variant_length", 50),
        )
        if initial["incomplete_parents"]:
            flags.append(INCOMPLETE_PARENT)
        if set(initial["reasons"]) - {INCOMPLETE_PARENT}:
            flags.append("LOCAL_RULE_NOT_PASSED")
        if flank_length != 400 or set(left + right) - set("ACGT"):
            flags.append("REFERENCE_FLANKS_UNRESOLVED")
        if supports["F"]["target"] or supports["M"]["target"]:
            flags.append("PARENT_TARGET_AFTER_FLANK_RECHECK")
        if supports["C"]["specific"] < 3:
            flags.append("CHILD_SUPPORT_NOT_REPRODUCED_WITH_FLANKS")
        if min(supports["F"]["depth"], supports["M"]["depth"]) < 10:
            flags.append("PARENT_FLANK_DEPTH_LT_MIN")
        if any(
            a["discriminating_reads"] < 3
            for alleles in coverage.values()
            for a in alleles
        ):
            flags.append("PARENT_ALLELE_COVERAGE_UNRESOLVED")
        if len(supports["C"]["strands"]) < 2:
            flags.append("SINGLE_STRAND_SUPPORT")
        if (
            event["origin_ambiguous"]
            or len({k[0] for k in event["parent_sequences"]}) > 1
        ):
            flags.append(FLAG)
        if event["chrom"].removeprefix("chr") not in {str(n) for n in range(1, 23)}:
            flags.append("PLOIDY_NOT_VALIDATED")
        output.append(
            dict(
                event,
                family_id=event.get("family_id")
                or json.dumps([members["F"], members["M"]]),
                local_recheck=initial,
                flank_recheck=supports,
                parent_allele_coverage=coverage,
                audit_flags=flags,
            )
        )
    return output, raw


def _independent_child_support(child):
    """Cross-check cached totals before trusting the two-strand gate."""
    names = child.get("specific_names")
    strands = child.get("strands")
    count = child.get("specific")
    return (
        isinstance(count, int)
        and not isinstance(count, bool)
        and count >= 3
        and isinstance(child.get("depth"), int)
        and child["depth"] >= count
        and isinstance(names, list)
        and len(names) == count
        and all(isinstance(n, str) and n and n != "*" for n in names)
        and len({molecule_id(n) for n in names}) == count
        and isinstance(strands, dict)
        and set(strands) == {"forward", "reverse"}
        and all(
            isinstance(n, int) and not isinstance(n, bool) and n > 0
            for n in strands.values()
        )
        and sum(strands.values()) == count
    )


def assign_tiers(events, *, sibling_events=()):
    """Apply the family-level gate after reviewing every child in the batch."""
    siblings = {}
    for row in events:
        key = (row.get("family_id"), row.get("trid"), row.get("child_sequence"))
        siblings.setdefault(key, set()).add(row["sample"])
    extra = {}
    for row in sibling_events:
        key = (row["family_id"], row["trid"], row["child_sequence"])
        extra.setdefault(key, set()).add(row["sample"])
    for event in events:
        key = (event.get("family_id"), event.get("trid"), event.get("child_sequence"))
        shared = siblings[key].copy()
        if event.get("origin_review"):
            shared.update(event.get("same_sequence_siblings") or ())
            shared.update(extra.get(key, ()))
        event["same_sequence_siblings"] = (
            sorted(shared - {event["sample"]}) if key[0] else []
        )
        flags = set(event["audit_flags"])
        if event.get("evidence_route") == ROUTE:
            event.pop("evidence_route")
            flags.add(FLAG)
        if event["same_sequence_siblings"]:
            flags.add("EXACT_TARGET_ALLELE_SHARED_WITH_SIBLING")
        if event.get("origin_ambiguous"):
            flags.add(FLAG)
        check = event.get("local_recheck", {})
        if check.get("incomplete_parents"):
            flags.add(INCOMPLETE_PARENT)
        audit = event.get("origin_review")
        pending = bool(
            audit
            and audit.get("status") in {"PENDING_FAMILY", "PROMOTED"}
            and audit.get("event_id") == event.get("event_id")
            and audit.get("evidence_sha256") == evidence_key(event, audit)
            and audit.get("reasons") == []
            and eligible(dict(event, audit_flags=flags), RATE)
            and flags == {FLAG}
        )
        if pending:
            flags.remove(FLAG)
        if not flags and check.get("incomplete_parents") != []:
            # Legacy tier records lack proof that two copies were checked.
            flags.add("CONFIDENCE_EVIDENCE_INCOMPLETE")
        support = event.get("flank_recheck", {})
        coverage = event.get("parent_allele_coverage", {})
        if not flags and not (
            event.get("local_recheck", {}).get("status") == "RULE_PASS"
            and event.get("family_id")
            and event.get("event_id")
            and set(support) == set("CFM")
            and _independent_child_support(support["C"])
            and all(
                support[r].get("depth", 0) >= 10
                and support[r].get("target") == 0
                and coverage.get(r)
                and all(a.get("discriminating_reads", 0) >= 3 for a in coverage[r])
                for r in ("F", "M")
            )
        ):
            flags.add("CONFIDENCE_EVIDENCE_INCOMPLETE")
        if not flags:
            tier = "HIGH_CONFIDENCE_CANDIDATE"
        elif flags & {
            "PARENT_TARGET_AFTER_FLANK_RECHECK",
            "PARENT_ALLELE_COVERAGE_UNRESOLVED",
            "PARENT_FLANK_DEPTH_LT_MIN",
            "PLOIDY_NOT_VALIDATED",
            "REFERENCE_FLANKS_UNRESOLVED",
            "LOCAL_RULE_NOT_PASSED",
            "CONFIDENCE_EVIDENCE_INCOMPLETE",
        }:
            tier = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        else:
            tier = "REVIEW_REQUIRED"
        if audit and audit.get("status") in {"PENDING_FAMILY", "PROMOTED"}:
            if pending and not flags:
                event.update(
                    original_strict_tier="REVIEW_REQUIRED",
                    original_strict_flags=[FLAG],
                    evidence_route=ROUTE,
                )
                audit["status"] = "PROMOTED"
            else:
                flags.add(FLAG)
                audit.update(
                    status="HELD", reasons=sorted(flags - {FLAG}) or ["FAMILY_VETO"]
                )
        event["audit_flags"] = sorted(flags)
        event["tier"] = tier
    return events


def review_cache(path, reference, *, rate=0.08, minimum=50, trgt_directory=None):
    """Return per-locus raw-BAM reviews. Apply sibling tiers after batch review."""

    raw = Path(path).read_bytes()
    local = json.loads(raw)
    if not local.get("source_bams"):
        raise ValueError("Full trio BAMs are required for review")
    result = locus_events(
        local,
        local["child"],
        [rate],
        minimum,
        str(path),
        hashlib.sha256(raw).hexdigest(),
    )
    events, _ = review(
        local,
        result["events"],
        reference,
        local["source_bams"],
        rate,
        trgt_directory=trgt_directory,
    )
    return events
