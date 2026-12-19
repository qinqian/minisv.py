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


def review(local, events, reference, bams, rate=0.08):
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
            flags.append("ORIGIN_AMBIGUOUS")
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


def assign_tiers(events):
    """Apply the family-level gate after reviewing every child in the batch."""
    for event in events:
        event["same_sequence_siblings"] = sorted(
            {
                other["sample"]
                for other in events
                if other["sample"] != event["sample"]
                and other["trid"] == event["trid"]
                and other["child_sequence"] == event["child_sequence"]
                and event.get("family_id")
                and other.get("family_id") == event["family_id"]
            }
        )
        if event["same_sequence_siblings"]:
            event["audit_flags"].append("EXACT_TARGET_ALLELE_SHARED_WITH_SIBLING")
        flags = set(event["audit_flags"])
        check = event.get("local_recheck", {})
        if check.get("incomplete_parents"):
            flags.add(INCOMPLETE_PARENT)
        elif not flags and check.get("incomplete_parents") != []:
            # Legacy tier records lack proof that two copies were checked.
            flags.add("CONFIDENCE_EVIDENCE_INCOMPLETE")
        support = event.get("flank_recheck", {})
        coverage = event.get("parent_allele_coverage", {})
        if not flags and not (
            event.get("local_recheck", {}).get("status") == "RULE_PASS"
            and event.get("family_id")
            and event.get("event_id")
            and set(support) == set("CFM")
            and support["C"].get("specific", 0) >= 3
            and len(support["C"].get("strands", {})) >= 2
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
        event["audit_flags"] = sorted(flags)
        event["tier"] = tier
    return events


def review_cache(path, reference, *, rate=0.08, minimum=50):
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
    events, _ = review(local, result["events"], reference, local["source_bams"], rate)
    return events
