"""Concrete C3 insertion review against four assembly-derived parent paths.

Parent readability and veto-only searches for shared alleles are independent.
"""

import hashlib
import re
from collections import Counter
from pathlib import Path

import edlib

from .trio_c3_only import indexed_fasta, spanning_reads, validate_trio
from .trio_parent_placement import (
    JUNCTION_FLANK,
    check_parent_placements,
    pending_checks,
)
from .trio_repeat_alleles import molecule_id
from .trio_vcf import bam_input_paths


def phase_inputs(bams, rate):
    """Bind the placement audit to the trio BAMs, indexes and error limit."""
    files = {}
    for role in "CFM":
        files[role] = []
        for path in bam_input_paths(bams[role]):
            if path.is_file():
                stat = path.stat()
                files[role].append(
                    [str(path.resolve()), stat.st_size, stat.st_mtime_ns]
                )
    return dict(files=files, rate=rate)


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def project_target(fields, position):
    """Project reference boundary into oriented assembly; reject gap interiors."""
    tags = [t[5:] for t in fields[12:] if t.startswith("cs:Z:")]
    if len(tags) != 1:
        return None
    cs = tags[0]
    tokens = re.findall(r":\d+|=[A-Za-z]+|\*[A-Za-z]{2}|[+-][A-Za-z]+", cs)
    if not cs or "".join(tokens) != cs:
        return None
    target, query = int(fields[7]), 0
    points = []
    for token in tokens:
        op = token[0]
        if op in ":=*":
            length = (
                int(token[1:]) if op == ":" else (1 if op == "*" else len(token) - 1)
            )
            if not length:
                return None
            if target <= position <= target + length:
                points.append(query + position - target)
            target += length
            query += length
        elif op == "+":
            if target == position:
                points.extend((query, query + len(token) - 1))
            query += len(token) - 1
        else:
            length = len(token) - 1
            if target < position < target + length:
                return None
            if position in (target, target + length):
                points.append(query)
            target += length
    # A gap exactly at a boundary has two valid projections, not one.
    if target != int(fields[8]) or query != int(fields[3]) - int(fields[2]):
        return None
    return points[0] if points and len(set(points)) == 1 else None


def spanning_placements(spec, chrom, left, right):
    """Yield the same spanning, high-quality primary PAF rows in all reviewers."""
    with open(spec["paf"]) as source:
        for number, line in enumerate(source, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip().split("\t")
            if len(f) < 12:
                raise ValueError(f"{spec['paf']}:{number}: incomplete PAF record")
            if f[5] != chrom:
                continue
            kinds = [t for t in f[12:] if t.startswith("tp:")]
            if len(kinds) > 1:
                raise ValueError(f"{spec['paf']}:{number}: duplicate PAF tp tag")
            if kinds in (["tp:A:S"], ["tp:A:i"]):
                continue
            try:
                if int(f[7]) <= left and int(f[8]) >= right and 20 <= int(f[11]) < 255:
                    for i in (1, 2, 3, 6):
                        int(f[i])
                    yield f
            except ValueError as exc:
                raise ValueError(
                    f"{spec['paf']}:{number}: invalid PAF coordinates or MAPQ"
                ) from exc


def single_placement(spec, chrom, left, right):
    rows = spanning_placements(spec, chrom, left, right)
    match = next(rows, None)
    return match if next(rows, None) is None else None


def valid_projection(f, reference_length):
    return (
        f[4] in ("+", "-")
        and 0 <= int(f[2]) < int(f[3]) <= int(f[1])
        and 0 <= int(f[7]) < int(f[8]) <= int(f[6])
        and (reference_length is None or int(f[6]) == reference_length)
    )


def _project_path(spec, chrom, left, right, anchor, reference_length):
    """Require a single spanning primary alignment before projecting its boundaries."""
    f = single_placement(spec, chrom, left, right)
    if f is None or not valid_projection(f, reference_length):
        return None
    bounds = [project_target(f, p) for p in (left, right, anchor)]
    if None in bounds:
        return None
    lo, hi, at = bounds
    if not lo < at < hi:
        return None
    with indexed_fasta(spec["fasta"]) as fasta:
        if f[0] not in fasta.references or fasta.get_reference_length(f[0]) != int(
            f[1]
        ):
            return None
        if f[4] == "+":
            sequence = fasta.fetch(f[0], int(f[2]) + lo, int(f[2]) + hi).upper()
        else:
            sequence = reverse_complement(
                fasta.fetch(f[0], int(f[3]) - hi, int(f[3]) - lo).upper()
            )
    if len(sequence) != hi - lo or set(sequence) - set("ACGT"):
        return None
    origin = dict(
        contig=f[0],
        strand=f[4],
        mapq=int(f[11]),
        fasta=str(spec["fasta"]),
        paf=str(spec["paf"]),
    )
    return sequence, at - lo, origin


def assembly_paths(haplotypes, chrom, left, right, anchor, *, reference_length=None):
    """Keep identical haplotype sequences, but reject reuse of one source contig."""
    if not haplotypes or set(haplotypes) != {"F0", "F1", "M0", "M1"}:
        return None, dict(unresolved="FOUR_PARENT_HAPLOTYPES_REQUIRED")
    paths, provenance = {}, {}
    for key, spec in haplotypes.items():
        if not spec or not spec.get("fasta") or not spec.get("paf"):
            return None, dict(unresolved=key)
        projected = _project_path(spec, chrom, left, right, anchor, reference_length)
        if projected is None:
            return None, dict(unresolved=key)
        sequence, at, origin = projected
        if any(
            previous["contig"] == origin["contig"]
            and Path(previous["fasta"]).samefile(origin["fasta"])
            for previous in provenance.values()
        ):
            return None, dict(unresolved=key, reason="REUSED_PARENT_CONTIG")
        paths[key] = (sequence, at)
        provenance[key] = origin
    return paths, provenance


def allele_readability(paths, reads, rate):
    result = {}
    for role in ("F", "M"):
        unique = {}
        for key, (sequence, _) in paths.items():
            if key.startswith(role):
                unique.setdefault(sequence, []).append(key)
        result[role] = []
        for sequence, keys in unique.items():
            names = []
            for read in reads[role]:
                distance = edlib.align(read["sequence"], sequence)["editDistance"]
                others = [
                    edlib.align(read["sequence"], other)["editDistance"]
                    for other in unique
                    if other != sequence
                ]
                if distance / max(1, len(read["sequence"])) <= rate and (
                    not others or min(others) - distance >= 5
                ):
                    names.append(read["name"])
            result[role].append(
                dict(models=keys, discriminating_reads=len(names), names=names)
            )
    return result


def review_insertion(job):
    """Review a concrete reference insertion against both haplotypes per parent."""
    return _review_insertion(job, None)


def _review_insertion(job, window):
    call, reference, bams, haplotypes, rate, family_id = job
    chrom, pos0 = call["chrom"], call["pos0"]
    if not isinstance(pos0, int) or isinstance(pos0, bool) or pos0 < 0:
        raise ValueError("Expected a nonnegative insertion position")
    ref, alt = (call.get("ref") or "").upper(), (call.get("alt") or "").upper()
    length = len(alt) - len(ref)
    result = dict(
        event_id=f"{call['sample']}.C3INS.{chrom}.{pos0}.{length}.{hashlib.sha256(alt.encode()).hexdigest()[:16]}",
        sample=call["sample"],
        family_id=family_id,
        chrom=chrom,
        start=pos0 + len(ref),
        end=pos0 + len(ref),
        type="INS",
        parent_placement_check=pending_checks(),
        delta=length,
        basis="REFERENCE",
        variant_class="de_novo_indel" if length < 50 else "de_novo_SV",
        branches=["C3_ASSEMBLY_BACKGROUND_INS"],
        c3_event_ids=call.get(
            "c3_event_ids", [call["event_id"]] if call.get("event_id") else []
        ),
        c3_record_ids=call.get("record_ids", []),
        audit_flags=list(call.get("audit_flags", [])),
    )
    flags = result["audit_flags"]
    if (
        call.get("type") != "INS"
        or call.get("basis") != "REFERENCE"
        or not isinstance(call["length"], int)
        or not ref
        or not set(ref + alt) <= set("ACGT")
        or not alt.startswith(ref)
        or length < 30
        or length != call["length"]
    ):
        flags.append("INSERTION_REPRESENTATION_UNRESOLVED")
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        return result
    if call.get("compatible_local_event_ids"):
        flags.append("POSSIBLE_LOCAL_DUPLICATE")
    anchor = pos0 + len(ref)
    left, right = max(0, anchor - 200), anchor + 200
    with indexed_fasta(reference) as fasta:
        if (
            chrom not in fasta.references
            or anchor < 200
            or right > fasta.get_reference_length(chrom)
        ):
            flags.append("REFERENCE_INTERVAL_UNAVAILABLE")
            result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
            return result
        reference_length = fasta.get_reference_length(chrom)
        validate_trio(bams, call["sample"], rate, chrom, reference_length)
        if fasta.fetch(chrom, pos0, anchor).upper() != ref:
            flags.append("REFERENCE_ANCHOR_MISMATCH")
            result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
            return result
        refseq = fasta.fetch(chrom, left, right).upper()
    if len(refseq) != 400 or set(refseq) - set("ACGT"):
        flags.append("REFERENCE_ALLELE_UNRESOLVED")
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        return result
    paths, provenance = assembly_paths(
        haplotypes, chrom, left, right, anchor, reference_length=reference_length
    )
    result["assembly_projection"] = provenance
    if paths is None:
        flags.append("PARENT_ASSEMBLY_PATH_UNRESOLVED")
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        return result
    inserted = alt[len(ref) :]
    target = refseq[: anchor - left] + inserted + refseq[anchor - left :]
    # Test the target on every parental background as well as the reference.
    alternatives = [target] + [
        seq[:at] + inserted + seq[at:] for seq, at in paths.values()
    ]
    parental = [seq for seq, _ in paths.values()]
    if any(
        edlib.align(seq, refseq)["editDistance"]
        - edlib.align(seq, target)["editDistance"]
        >= 10
        for seq in parental
    ):
        flags.append("PARENT_ASSEMBLY_CONTAINS_TARGET")
    result["reference_allele"], result["child_sequence"] = refseq, target
    result["parent_paths"] = {k: s for k, (s, _) in paths.items()}
    raw = {role: spanning_reads(bam, chrom, left, right) for role, bam in bams.items()}
    support, details = {}, {}
    for role, reads in raw.items():
        details[role] = []
        for read in reads:
            da = min(
                edlib.align(read["sequence"], s)["editDistance"] for s in alternatives
            )
            dp = min(edlib.align(read["sequence"], s)["editDistance"] for s in parental)
            details[role].append(
                dict(
                    name=read["name"],
                    reverse=read["reverse"],
                    alt_distance=da,
                    parent_distance=dp,
                    specific=dp - da >= 10
                    and da / max(1, len(read["sequence"])) <= rate,
                    target=da <= dp and da / max(1, len(read["sequence"])) <= rate,
                )
            )
        specific = [r for r in details[role] if r["specific"]]
        support[role] = dict(
            depth=len(reads),
            specific=len(specific),
            target=sum(r["target"] for r in details[role]),
            specific_names=[r["name"] for r in specific],
            target_names=[r["name"] for r in details[role] if r["target"]],
            strands=dict(
                Counter("reverse" if r["reverse"] else "forward" for r in specific)
            ),
        )
    result["flank_recheck"], result["read_evidence"] = support, details
    backgrounds = set()
    for seq, at in [(refseq, anchor - left), *paths.values()]:
        if min(at, len(seq) - at) >= JUNCTION_FLANK:
            before, after = seq[at - JUNCTION_FLANK : at], seq[at : at + JUNCTION_FLANK]
            backgrounds.add((before + after, before + inserted + after))
    with indexed_fasta(reference) as fasta:
        check_parent_placements(result, bams, fasta, rate, raw, backgrounds)
    attempts = []
    # Intermediate windows can resolve haplotypes before spanning depth drops.
    flanks = (200, 500, 1000, 2000, 3000, 4000, 5000) if window is None else (window,)
    for flank in flanks:
        a, b = (flank, flank) if window is None else window
        pl, pr = anchor - a, anchor + b
        if pl < 0 or pr > reference_length:
            break
        ppaths, origin = (
            (paths, provenance)
            if flank == 200
            else assembly_paths(
                haplotypes, chrom, pl, pr, anchor, reference_length=reference_length
            )
        )
        if ppaths is None:
            attempts.append(dict(flank=flank, unresolved=origin))
            continue
        preads = (
            raw
            if flank == 200
            else {r: spanning_reads(bams[r], chrom, pl, pr) for r in ("F", "M")}
        )
        coverage = allele_readability(ppaths, preads, rate)
        attempt = dict(
            flank=flank,
            coverage=coverage,
            depth={
                r: (
                    len(preads[r])
                    if window is None
                    else len({molecule_id(read["name"]) for read in preads[r]})
                )
                for r in ("F", "M")
            },
        )
        attempts.append(attempt)
        if min(attempt["depth"].values()) >= 10 and all(
            a["discriminating_reads"] >= 3 for rows in coverage.values() for a in rows
        ):
            result["parent_allele_coverage"] = coverage
            result["parent_readability_flank"] = flank
            break
    result["parent_readability_attempts"] = attempts
    if "parent_allele_coverage" not in result:
        flags.append("PARENT_ALLELE_COVERAGE_UNRESOLVED")
        result["phase_inputs"] = phase_inputs(bams, rate)
    if support["C"]["specific"] < 3:
        flags.append("CHILD_SUPPORT_NOT_REPRODUCED_WITH_FLANKS")
    if len(support["C"]["strands"]) < 2:
        flags.append("SINGLE_STRAND_SUPPORT")
    if min(support[r]["depth"] for r in ("F", "M")) < 10:
        flags.append("PARENT_FLANK_DEPTH_LT_MIN")
    if any(support[r]["target"] for r in ("F", "M")):
        flags.append("PARENT_TARGET_AFTER_FLANK_RECHECK")
    if chrom.removeprefix("chr") not in {str(i) for i in range(1, 23)}:
        flags.append("PLOIDY_NOT_VALIDATED")
    result["audit_flags"] = sorted(set(flags))
    result["tier"] = (
        "HIGH_CONFIDENCE_CANDIDATE"
        if not flags
        else (
            "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
            if any(
                f.startswith("PARENT_") or f == "PLOIDY_NOT_VALIDATED" for f in flags
            )
            else "REVIEW_REQUIRED"
        )
    )
    return result
