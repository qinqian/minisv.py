"""Unify catalog allele discovery and audited C3 evidence without truth input.

Local events use parent-relative sequence semantics, not reference VCF semantics.
Cached full-read distances are sufficient statistics for the error-rate sweep.
"""
import concurrent.futures
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from .trio_local import new_directory

INCOMPLETE_PARENT = "INCOMPLETE_PARENT_GENOTYPE"


def _complete_parent(parent, role, models):
    """Validate both called copies before collapsing identical sequences for depth."""
    gt = parent.get("gt")
    alleles = parent.get("alleles")
    if (
        not isinstance(gt, list)
        or len(gt) != 2
        or any(not isinstance(i, int) or isinstance(i, bool) or i < 0 for i in gt)
        or not isinstance(alleles, list)
        or len(alleles) != 2
    ):
        return False
    expected = {}
    lengths = []
    for index, allele in enumerate(alleles):
        if not isinstance(allele, dict) or allele.get("index") != index:
            return False
        length, choices = allele.get("length"), allele.get("sequences")
        if (
            not isinstance(length, int)
            or isinstance(length, bool)
            or not isinstance(choices, list)
            or not choices
        ):
            return False
        lengths.append(length)
        for version, seq in enumerate(choices):
            if not isinstance(seq, str) or len(seq) != length or set(seq) - set("ACGT"):
                return False
            expected[f"{role}{index}.{version}"] = seq
    # Earlier caches stored AL only in the two indexed allele records.
    if parent.get("al", lengths) != lengths:
        return False
    distinct = set(expected.values())
    if len(distinct) != len(set(gt)):
        return False
    # Both labels of an equal-length heterozygote retain both alternatives.
    for allele in alleles:
        if allele["sequences"] != sorted(
            s for s in distinct if len(s) == allele["length"]
        ):
            return False
    return expected == {k: v for k, v in models.items() if k.startswith(role)}


def incomplete_parents(local):
    family = local.get("family") or {}
    return [
        role
        for role in ("F", "M")
        if not _complete_parent(family.get(role) or {}, role, local["models"])
    ]


def digest(value):
    return hashlib.sha256(value.encode()).hexdigest()


def checked_reads(local, role):
    """Only complete, unique molecule observations can contribute depth."""
    reads = local["full_reads"][role]
    seen = set()
    for row in reads:
        name = row["name"]
        if not name or name in seen:
            raise ValueError("Duplicate molecule or empty name in cached evidence")
        seen.add(name)
        if (
            row["length"] <= 0
            or set(row["distances"]) != set(local["models"])
            or any(not isinstance(v, int) or v < 0 for v in row["distances"].values())
        ):
            raise ValueError(f"Invalid cached distances or length for {name}")
    return reads


def classify(
    local, child_key, delta, rate, min_reads=3, min_depth=10, margin=10, minimum=50
):
    """Apply inclusive length and distance cutoffs to a single child model."""
    if not 0 < rate < 1 or min(min_reads, min_depth, margin, minimum) < 1:
        raise ValueError("Invalid classification thresholds")
    if not all(any(k.startswith(role) for k in local["models"]) for role in "FM"):
        raise ValueError("Both parental models required")
    counts, novel, depth, names = {}, {}, {}, {}
    for role in ("C", "F", "M"):
        reads = checked_reads(local, role)
        depth[role] = len(reads)
        target = [
            r
            for r in reads
            if r["distances"][child_key] == min(r["distances"].values())
            and r["distances"][child_key] / max(1, r["length"]) <= rate
        ]
        counts[role] = len(target)
        specific = [
            r
            for r in target
            if min(v for k, v in r["distances"].items() if k.startswith(("F", "M")))
            - r["distances"][child_key]
            >= margin
        ]
        novel[role] = len(specific)
        names[role] = [r["name"] for r in specific]
    missing = incomplete_parents(local)
    reasons = [INCOMPLETE_PARENT] if missing else []
    if abs(delta) < minimum:
        reasons.append(f"BELOW_{minimum}_BP")
    if novel["C"] < min_reads:
        reasons.append("CHILD_SPECIFIC_READS_LT_MIN")
    if min(depth["F"], depth["M"]) < min_depth:
        reasons.append("PARENT_SPANNING_DEPTH_LT_MIN")
    if counts["F"] or counts["M"]:
        reasons.append("PARENT_TARGET_SUPPORT")
    return dict(
        status="RULE_PASS" if not reasons else "REVIEW",
        reasons=reasons,
        incomplete_parents=missing,
        depth=depth,
        target_support=counts,
        novel_support=novel,
        novel_read_names=names,
    )


def catalog_interval(local):
    """New caches store coordinates directly. Recover legacy catalog IDs."""
    if all(k in local for k in ("chrom", "start", "end")):
        chrom, start, end = local["chrom"], int(local["start"]), int(local["end"])
    else:
        match = re.fullmatch(r"(.+?)_(\d+)_(\d+)(?:_.*)?", local["trid"])
        if not match:
            raise ValueError(f"Invalid catalog coordinates: {local['trid']}")
        chrom, start, end = match[1], int(match[2]), int(match[3])
    if not chrom or start < 0 or end <= start:
        raise ValueError(f"Invalid catalog coordinates: {local['trid']}")
    return chrom, start, end


def process_locus(job):
    sample, path, rates = job[:3]
    minimum = job[3] if len(job) > 3 else 50
    raw = Path(path).read_bytes()
    return locus_events(
        json.loads(raw), sample, rates, minimum, path, hashlib.sha256(raw).hexdigest()
    )


def locus_events(local, sample, rates, minimum, path, input_hash):
    """Group equally optimal transmissions by signed delta and child sequence."""
    if (
        not rates
        or any(not 0 < r < 1 for r in rates)
        or isinstance(minimum, bool)
        or not isinstance(minimum, int)
        or minimum < 1
    ):
        raise ValueError("Invalid thresholds")
    if local["child"] != sample:
        raise ValueError(f"Sample mismatch: {path}")
    if not local.get("full_reads"):
        raise ValueError(f"Missing full BAM evidence: {path}")
    chrom, start, end = catalog_interval(local)
    transmissions = local["transmissions"]
    if not transmissions:
        return dict(
            events=[],
            input_hash=input_hash,
            path=path,
            warning=INCOMPLETE_PARENT
            if incomplete_parents(local)
            else "NO_SUPPORTED_DIPLOID_TRANSMISSION",
        )
    best = min(t["total_edit_distance"] for t in transmissions)
    ties = [t for t in transmissions if t["total_edit_distance"] == best]
    groups = {}
    for t in ties:
        for ck, pk in [
            (t["paternal_child"], t["father"]),
            (t["maternal_child"], t["mother"]),
        ]:
            cs, ps = local["models"][ck], local["models"][pk]
            delta = len(cs) - len(ps)
            if abs(delta) < minimum:
                continue
            key = (cs, delta)
            if key not in groups:
                groups[key] = dict(
                    child_key=ck, child_sequence=cs, delta=delta, parents={}
                )
            groups[key]["parents"][pk] = ps
    events = []
    for (seq, delta), g in groups.items():
        key = g["child_key"]
        event_id = f'{sample}.{local["trid"]}.{digest(seq)[:16]}.{delta:+d}'
        event = dict(
            event_id=event_id,
            sample=sample,
            trid=local["trid"],
            chrom=chrom,
            start=start,
            end=end,
            type="INS" if delta > 0 else "DEL",
            delta=delta,
            basis="PARENT_ALLELE",
            minimum_variant_length=minimum,
            child_sequence=seq,
            child_model=key,
            parent_sequences=g["parents"],
            best_transmission_ties=len(ties),
            origin_ambiguous=len({k[0] for k in g["parents"]}) > 1,
            branches=["LOCAL_SEQUENCE"],
            c3_event_ids=[],
            c3_record_ids=[],
            evidence={
                str(rate): classify(local, key, delta, rate, minimum=minimum)
                for rate in rates
            },
        )
        events.append(event)
    return dict(events=events, input_hash=input_hash, path=path)


def related(c3, local):
    if (
        c3["sample"] != local["sample"]
        or c3["chrom"] != local["chrom"]
        or c3["type"] != local["type"]
    ):
        return False
    if local["trid"] not in c3["overlapping_local_loci"]:
        return False
    if (
        min(c3["length"], abs(local["delta"])) / max(c3["length"], abs(local["delta"]))
        < 0.5
    ):
        return False
    names = set().union(*(set(r["names"]) for r in c3["records"]))
    # Association is deliberately tagged as compatibility, not sequence identity.
    supported = set().union(
        *(set(v["novel_read_names"]["C"]) for v in local["evidence"].values())
    )
    return len(names & supported) >= 2


def run(
    manifest_path,
    output,
    rates=(0.05, 0.06, 0.08),
    workers=16,
    minimum=50,
    *,
    empty_samples=(),
):
    """Write a threshold sweep and optional C3 associations to a fresh directory."""
    if not rates or any(not 0 < r < 1 for r in rates):
        raise ValueError("Error rates must lie between zero and one")
    if len(set(round(rate * 100) for rate in rates)) != len(rates):
        raise ValueError("Error rates would overwrite the same result")
    if any(
        isinstance(v, bool) or not isinstance(v, int) or v < 1
        for v in (workers, minimum)
    ):
        raise ValueError("workers and minimum must be positive integers")
    manifest = json.loads(Path(manifest_path).read_text())
    jobs = []
    samples = set()
    for item in manifest["samples"]:
        sample = item["sample"]
        if not sample or sample in samples:
            raise ValueError("Sample names must be unique and nonempty")
        samples.add(sample)
        directory = Path(item["local_directory"])
        paths = sorted(directory.glob("*.json"))
        if sample in empty_samples:
            if paths or not directory.is_dir():
                raise ValueError(f"Expected an empty local directory for {sample}")
            continue
        if not paths:
            raise ValueError(f"No local evidence files for {sample}")
        jobs.extend((sample, str(path), list(rates), minimum) for path in paths)
    if not jobs and not (samples and samples == set(empty_samples)):
        raise ValueError("No local evidence files")
    with new_directory(output) as stage:
        return _write_results(manifest, jobs, stage, rates, workers, minimum)


def _write_results(manifest, jobs, out, rates, workers, minimum):
    events, hashes, warnings = [], {}, []
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for result in pool.map(process_locus, jobs, chunksize=8):
            events.extend(result["events"])
            hashes[result["path"]] = result["input_hash"]
            if result.get("warning"):
                warnings.append(dict(path=result["path"], warning=result["warning"]))
    c3_bytes = (
        Path(manifest["c3_audit"]).read_bytes() if manifest.get("c3_audit") else b"[]"
    )
    c3 = json.loads(c3_bytes)
    if len({event["event_id"] for event in events}) != len(events):
        raise ValueError("Duplicate local event in cache")
    by_locus = {}
    for e in events:
        by_locus.setdefault((e["sample"], e["trid"]), []).append(e)
    for c in c3:
        hits = [
            e
            for trid in dict.fromkeys(c["overlapping_local_loci"])
            for e in by_locus.get((c["sample"], trid), [])
            if related(c, e)
        ]
        for e in hits:
            if "C3_COMPATIBLE" not in e["branches"]:
                e["branches"].append("C3_COMPATIBLE")
            e["c3_event_ids"].append(c["event_id"])
            e["c3_record_ids"].extend(c["record_ids"])
        # Preserve C3 representations and their original evidence, even without a local match.
        c["compatible_local_event_ids"] = [e["event_id"] for e in hits]
        c.pop("compatible_truth_ids", None)
    summary = {}
    for rate in rates:
        selected = [
            e for e in events if e["evidence"][str(rate)]["status"] == "RULE_PASS"
        ]
        summary[str(rate)] = dict(
            rule_pass_events=len(selected),
            rule_pass_loci=len({(e["sample"], e["trid"]) for e in selected}),
            sample_events=dict(Counter(e["sample"] for e in selected)),
            sample_loci={
                s["sample"]: len(
                    {e["trid"] for e in selected if e["sample"] == s["sample"]}
                )
                for s in manifest["samples"]
            },
            local_only_events=sum(not e["c3_event_ids"] for e in selected),
        )
        with (out / f"rule_pass_{round(rate * 100):02d}.jsonl").open("w") as f:
            for e in selected:
                f.write(json.dumps(e) + "\n")
    with (out / "all_local_events.jsonl").open("w") as f:
        for e in events:
            f.write(json.dumps(e) + "\n")
    (out / "c3_evidence.json").write_text(json.dumps(c3, indent=2))
    with (out / "unified_candidates.jsonl").open("w") as f:
        for e in events:
            f.write(json.dumps(dict(kind="LOCAL_ALLELE_EVENT", **e)) + "\n")
        for c in c3:
            f.write(json.dumps(dict(kind="C3_REPRESENTATION", **c)) + "\n")
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    (out / "provenance.json").write_text(
        json.dumps(
            dict(
                manifest=manifest,
                rates=list(rates),
                workers=workers,
                local_files=len(jobs),
                local_events=len(events),
                warnings=warnings,
                hashes=hashes,
                c3_sha256=hashlib.sha256(c3_bytes).hexdigest(),
                module_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                criteria=dict(
                    min_child_specific_reads=3,
                    min_parent_depth=10,
                    parent_target_support=0,
                    edit_margin=10,
                    minimum_variant_length=minimum,
                ),
                interpretation="RULE_PASS is an uncalibrated candidate tier, not validated DNM",
            ),
            indent=2,
        )
    )
    (out / "status.json").write_text(
        json.dumps(dict(stage="COMPLETE", local_files=len(jobs)))
    )
    return summary
