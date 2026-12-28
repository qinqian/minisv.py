"""Internal phase evidence for repeat-aware review of existing INS candidates.

HP labels alone do not establish readability. Both parental groups require a
linked high-quality heterozygous marker and separately reproduced sequences.
No event coordinates or truth labels are encoded in the decision rules.
"""
import re
from collections import Counter, defaultdict

import edlib
import pysam

from .trio_c3_only import spanning_reads, validate_trio
from .trio_insertion import assembly_paths, phase_inputs
from .trio_locus import query_interval
from .trio_parent_placement import FLANK, project_sequence, unique_reads

COVERAGE = "PARENT_ALLELE_COVERAGE_UNRESOLVED"


def consensus(sequences):
    """Reference-free medoid followed by majority aligned base/gap voting."""
    if not sequences:
        return None
    guide = min(
        sorted(set(sequences)),
        key=lambda s: sum(edlib.align(s, t)["editDistance"] for t in sequences),
    )
    bases = [Counter() for _ in guide]
    insertions = [Counter() for _ in range(len(guide) + 1)]
    for sequence in sequences:
        alignment = edlib.align(sequence, guide, task="path")
        q, t = 0, 0
        ins = defaultdict(str)
        for size, op in re.findall(r"(\d+)([=XID])", alignment["cigar"]):
            size = int(size)
            if op in "=X":
                for offset in range(size):
                    bases[t + offset][sequence[q + offset]] += 1
                q += size
                t += size
            elif op == "I":
                ins[t] += sequence[q : q + size]
                q += size
            else:
                for offset in range(size):
                    bases[t + offset][""] += 1
                t += size
        for boundary in range(len(insertions)):
            insertions[boundary][ins[boundary]] += 1
    output = []
    ambiguous = []
    for i in range(len(guide) + 1):
        choice, count = insertions[i].most_common(1)[0]
        if count / len(sequences) < 0.8:
            ambiguous.append(["insertion", i])
        output.append(choice)
        if i < len(guide):
            choice, count = bases[i].most_common(1)[0]
            if count / len(sequences) < 0.8:
                ambiguous.append(["base", i])
            output.append(choice)
    return dict(
        sequence="".join(output), ambiguous_columns=ambiguous, depth=len(sequences)
    )


def phase_groups(bam, chrom, left, right, search=15000):
    """Use the same unique alignment for phase, bases and target projection."""
    raw = {}
    groups = defaultdict(list)
    sites = defaultdict(lambda: defaultdict(list))
    for name, read in unique_reads(bam, chrom, left, right).items():
        sequence = project_sequence(read, query_interval(read, left, right, 0))
        if not sequence or set(sequence) - set("ACGT"):
            continue
        row = dict(name=name, sequence=sequence, reverse=read.is_reverse)
        raw[name] = row
        hp = read.get_tag("HP") if read.has_tag("HP") else None
        ps = read.get_tag("PS") if read.has_tag("PS") else None
        if not (
            isinstance(hp, int) and hp in (1, 2) and isinstance(ps, int) and ps >= 0
        ):
            continue
        groups[ps, hp].append(row)
        qualities = read.query_qualities
        if qualities is None:
            continue
        for q, r in read.get_aligned_pairs(matches_only=True):
            if not left - search <= r < right + search or not 20 <= qualities[q] < 255:
                continue
            base = read.query_sequence[q].upper()
            if base in "ACGT":
                sites[ps, r][hp].append((name, base))
    markers = []
    for (ps, pos), hps in sites.items():
        votes = {hp: Counter(b for _, b in hps[hp]) for hp in (1, 2)}
        if any(sum(v.values()) < 3 for v in votes.values()):
            continue
        tops = {hp: vs.most_common(1)[0] for hp, vs in votes.items()}
        if tops[1][0] == tops[2][0]:
            continue
        if any(
            count / sum(votes[hp].values()) < 0.9 for hp, (_, count) in tops.items()
        ):
            continue
        markers.append(
            dict(
                ps=ps,
                pos0=pos,
                alleles={
                    str(hp): dict(
                        base=base,
                        count=count,
                        depth=sum(votes[hp].values()),
                        names=[n for n, b in hps[hp] if b == base],
                    )
                    for hp, (base, count) in tops.items()
                },
            )
        )
    return raw, groups, markers


def _linked(rows, marker, hp):
    names = set(marker["alleles"][str(hp)]["names"])
    return [r for r in rows if r["name"] in names]


def _supported(rows):
    return len(rows) >= 3 and len({r["reverse"] for r in rows}) == 2


def _select_marker(groups, markers, ps, anchor):
    """Choose by physical linkage, never by agreement with the target."""
    ordered = sorted(
        (m for m in markers if m["ps"] == ps),
        key=lambda m: (abs(m["pos0"] - anchor), m["pos0"]),
    )
    for marker in ordered:
        if all(
            _supported(_linked(groups.get((ps, hp), []), marker, hp)) for hp in (1, 2)
        ):
            return marker
    return ordered[0]  # Report why the closest marker failed.


def _review_group(rows, marker, hp, templates, targets, rate):
    linked = _linked(rows, marker, hp)
    flags = []
    if len(rows) < 3:
        flags.append("PHASE_GROUP_DEPTH_LT_3")
    if len({r["reverse"] for r in rows}) < 2:
        flags.append("PHASE_GROUP_SINGLE_STRAND")
    if not _supported(linked):
        flags.append("MARKER_LINKED_MOLECULES_INSUFFICIENT")
    c, strands = _strand_consensus(rows)
    subset = consensus([r["sequence"] for r in linked])
    best = []
    if not c:
        flags.append("NO_CONSENSUS")
    else:
        if not _agrees(subset, c):
            flags.append("MARKER_LINKED_CONSENSUS_DISCORDANT")
        if c["ambiguous_columns"]:
            flags.append("CONSENSUS_AMBIGUOUS")
        if not all(_agrees(s, c) for s in strands.values()):
            flags.append("STRAND_CONSENSUS_DISCORDANT")
        distances = {
            k: edlib.align(c["sequence"], s)["editDistance"]
            for k, s in templates.items()
        }
        dp = min(distances.values())
        dt = min(edlib.align(c["sequence"], t)["editDistance"] for t in targets)
        c.update(parent_distance=dp, target_distance=dt)
        best = [k for k, d in distances.items() if d == dp]
        if dp > rate * len(c["sequence"]) or dt - dp < 10:
            flags.append("PARENT_CONSENSUS_NOT_TARGET_NEGATIVE")
    return dict(
        hp=hp,
        depth=len(rows),
        names=[r["name"] for r in rows],
        marker_pos0=marker["pos0"],
        linked_depth=len(linked),
        linked_names=[r["name"] for r in linked],
        linked_consensus=subset,
        flags=flags,
        consensus=c,
        strand_consensus=strands,
        best_paths=best,
    )


def _strand_consensus(rows):
    return consensus([r["sequence"] for r in rows]), {
        str(s): consensus([r["sequence"] for r in rows if r["reverse"] == s])
        for s in (False, True)
    }


def _agrees(other, vote):
    return (
        other
        and not other["ambiguous_columns"]
        and other["sequence"] == vote["sequence"]
    )


def _path_coverage(templates, reports):
    # Assembly haplotype numbers need not follow the BAM HP convention.
    # Two identical local paths still require two marker-linked HP groups.
    if len(set(templates.values())) == 1:
        return True
    best = [r["best_paths"] for r in reports]
    return all(len(b) == 1 for b in best) and best[0] != best[1]


def review_phase(event, bams, rate=0.08, *, target_models=None):
    """Collect parental evidence without classifying the event."""
    chrom, anchor = event["chrom"], event["start"]
    result = dict(
        event_id=event["event_id"],
        original_tier=event["tier"],
        policy="REPEAT_PHASE_EVIDENCE_V1",
        parents={},
    )
    for role in "FM":
        templates = {
            k: s
            for k, s in event["parent_paths"].items()
            if k in (role + "0", role + "1")
        }
        raw, groups, markers = phase_groups(
            bams[role], chrom, anchor - FLANK, anchor + FLANK
        )
        attempts = []
        for ps in sorted({m["ps"] for m in markers}):
            marker = _select_marker(groups, markers, ps, anchor)
            if len(templates) != 2:
                break
            reports = [
                _review_group(
                    groups.get((ps, hp), []),
                    marker,
                    hp,
                    templates,
                    target_models or (event["child_sequence"],),
                    rate,
                )
                for hp in (1, 2)
            ]
            covered = _path_coverage(templates, reports)
            attempts.append(
                dict(
                    ps=ps,
                    groups=reports,
                    paths_covered=covered,
                    passed=covered and all(not r["flags"] for r in reports),
                )
            )
        result["parents"][role] = dict(
            depth=len(raw),
            unphased_or_other=len(raw) - sum(map(len, groups.values())),
            markers=markers,
            attempts=attempts,
            passed=any(a["passed"] for a in attempts),
        )
    passed = all(p["passed"] for p in result["parents"].values())
    flags = list(event["audit_flags"])
    if not passed:
        flags.append("PHASE_PARENT_READABILITY_UNRESOLVED")
    result.update(audit_flags=flags, tier=event["tier"], parents_passed=passed)
    return result


def _placement_negative(event):
    checks = event.get("parent_placement_check") or {}
    for role in "FM":
        check = checks.get(role) or {}
        if check.get("status") != "NEGATIVE" or any(
            check.get(key) != []
            for key in (
                "short_names",
                "shifted_names",
                "unresolved_names",
                "full_names",
            )
        ):
            return False
    return True


def _child_review(event, bam, models):
    anchor = event["start"]
    support = event.get("flank_recheck", {}).get("C", {})
    names = set(support.get("specific_names", []))
    rows = [
        r
        for r in spanning_reads(bam, event["chrom"], anchor - FLANK, anchor + FLANK)
        if r["name"] in names
    ]
    c, strands = _strand_consensus(rows)
    matched = [k for k, s in models.items() if c and c["sequence"] == s]
    passed = bool(
        len(rows) == len(names) == support.get("specific", 0) >= 3
        and c
        and not c["ambiguous_columns"]
        and matched
        and all(_agrees(s, c) for s in strands.values())
    )
    return dict(
        passed=passed,
        consensus=c,
        strands=strands,
        matched_backgrounds=matched,
        names=[r["name"] for r in rows],
    )


def _valid_target(event):
    """Accept only concrete autosomal F04 insertions, including 30-49 bp."""
    delta = event.get("delta")
    anchor = event.get("start")
    target = event.get("child_sequence")
    ref = event.get("reference_allele")
    return (
        isinstance(delta, int)
        and delta >= 30
        and isinstance(anchor, int)
        and anchor >= FLANK
        and anchor == event.get("end")
        and event.get("chrom", "").removeprefix("chr") in {str(i) for i in range(1, 23)}
        and isinstance(target, str)
        and len(target) == 2 * FLANK + delta
        and not set(target) - set("ACGT")
        and target[:FLANK] + target[-FLANK:] == ref
    )


def _with_phase_evidence(event, bams, haplotypes, rate=0.08):
    """Attach diagnostic evidence only, preserving every F04 decision and flag."""
    if (
        event.get("type") != "INS"
        or event.get("basis") != "REFERENCE"
        or COVERAGE not in event.get("audit_flags", [])
        or event.get("tier") != "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        or not _valid_target(event)
    ):
        return event
    chrom, anchor = event["chrom"], event["start"]
    with pysam.AlignmentFile(bams["C"], "rb", require_index=True) as child:
        length = child.get_reference_length(chrom)
    validate_trio(bams, event["sample"], rate, chrom, length)
    result = dict(event)
    if event.get("phase_inputs") != phase_inputs(bams, rate):
        result["marker_assisted_review"] = dict(
            tier=event["tier"], audit_flags=["PHASE_INPUT_MISMATCH"]
        )
        return result
    paths, projection = assembly_paths(
        haplotypes,
        chrom,
        anchor - FLANK,
        anchor + FLANK,
        anchor,
        reference_length=length,
    )
    if (
        not paths
        or projection != event.get("assembly_projection")
        or {k: s for k, (s, _) in paths.items()} != event.get("parent_paths")
    ):
        result["marker_assisted_review"] = dict(
            tier=event["tier"], audit_flags=["PHASE_ASSEMBLY_PATH_MISMATCH"]
        )
        return result
    inserted = event["child_sequence"][FLANK:-FLANK]
    models = {"reference_background": event["child_sequence"]}
    models.update({k: s[:at] + inserted + s[at:] for k, (s, at) in paths.items()})
    audit = review_phase(event, bams, rate, target_models=set(models.values()))
    flags = audit["audit_flags"]
    if not _placement_negative(event):
        flags.append("PHASE_PARENT_PLACEMENT_NOT_NEGATIVE")
    for role in "FM":
        support = event.get("flank_recheck", {}).get(role, {})
        if (
            support.get("depth", 0) < 10
            or audit["parents"][role]["depth"] != support["depth"]
            or support.get("target") != 0
            or support.get("target_names") != []
        ):
            flags.append("PHASE_PARENT_EVIDENCE_CONFLICT")
            break
    audit["child_consensus"] = _child_review(event, bams["C"], models)
    audit["child_consensus"]["projected_offsets"] = {
        k: at for k, (_, at) in paths.items()
    }
    if not audit["child_consensus"]["passed"]:
        flags.append("PHASE_CHILD_CONSENSUS_UNRESOLVED")
    result["marker_assisted_review"] = audit
    return result
