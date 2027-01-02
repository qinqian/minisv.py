"""Reference-allele review of C3 deletions, including unresolved local links."""

from collections import Counter, defaultdict, deque
from pathlib import Path

import edlib
import pysam

from .trio_local import validate_bams
from .trio_locus import query_interval
from .trio_parent_placement import (
    FLANK,
    JUNCTION_FLANK,
    check_parent_placements,
    pending_checks,
    project_sequence,
    unique_reads,
)
from .trio_phase_tags import phase_pair


def indexed_fasta(path):
    """Read an existing index. A review must never create an index alongside an input."""
    index = Path(f"{path}.fai")
    if not index.is_file():
        raise ValueError(f"FASTA index required: {index}")
    if Path(path).samefile(index):
        raise ValueError("FASTA and index must be distinct")
    return pysam.FastaFile(str(path), filepath_index=str(index))


def validate_trio(bams, sample, rate, chrom, reference_length):
    """Check role and sample identity when read groups identify the samples."""
    if not isinstance(rate, (int, float)) or not 0 < rate < 1:
        raise ValueError("Expected an error rate between zero and one")
    if not sample or set(bams) != set("CFM"):
        raise ValueError("Expected a child sample and three trio BAMs")
    validate_bams(bams)
    seen = {sample}
    for role, path in bams.items():
        with pysam.AlignmentFile(path, "rb", require_index=True) as source:
            if (
                chrom not in source.references
                or source.get_reference_length(chrom) != reference_length
            ):
                raise ValueError(f"{role}: BAM/reference contig mismatch for {chrom}")
            names = {
                r["SM"] for r in source.header.to_dict().get("RG", []) if r.get("SM")
            }
            if len(names) > 1 or (role == "C" and names and names != {sample}):
                raise ValueError(f"{role}: BAM sample mismatch")
            if role != "C" and seen & names:
                raise ValueError("Distinct BAM samples required")
            seen.update(names)


def spanning_reads(bam, chrom, left, right, *, junction=None):
    """Collect unambiguous primary molecules in reference orientation."""
    rows = []
    for name, read in unique_reads(bam, chrom, left, right).items():
        sequence = project_sequence(read, query_interval(read, left, right, 0))
        if not sequence or set(sequence) - set("ACGT"):
            continue
        row = dict(name=name, reverse=read.is_reverse, sequence=sequence)
        if junction is not None:
            inner = query_interval(read, *junction, 0)
            row["junction"] = project_sequence(read, inner) if inner else ""
            pair = phase_pair(read)
            if pair:
                row["HP"], row["PS"] = pair
        rows.append(row)
    return rows


def group_calls(rows, minimum=50):
    """Group exact reference intervals. Nearby intervals remain separate jobs."""
    if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 30:
        raise ValueError("Minimum length must be an integer of at least 30 bp")
    groups = defaultdict(list)
    for row in rows:
        if row["type"] != "DEL" or row["basis"] != "REFERENCE":
            continue
        if (
            not isinstance(row["length"], int)
            or isinstance(row["length"], bool)
            or row["length"] <= 0
            or not isinstance(row["pos0"], int)
            or isinstance(row["pos0"], bool)
            or row["pos0"] < 0
        ):
            raise ValueError(
                "Expected a nonnegative position and a positive deletion length"
            )
        if row["length"] < minimum:
            continue
        key = row["sample"], row["chrom"], row["pos0"], row["length"]
        groups[key].append(row)

    # Proximity proposes competing templates, never identity. Do not mutate
    # the input records or propagate a local link across intervals.
    nearby = defaultdict(deque)
    result = {}
    for key in sorted(groups):
        sample, chrom, pos, length = key
        previous = nearby[sample, chrom]
        while previous and pos - previous[0][0] > 20:
            previous.popleft()
        neighbors = []
        group = [dict(row, nearby_deletions=neighbors) for row in groups[key]]
        result[key] = group
        for other_pos, other_length, other_neighbors in previous:
            if (
                abs(pos + length - other_pos - other_length) <= 20
                and min(length, other_length) / max(length, other_length) >= 0.8
            ):
                neighbors.append((other_pos, other_length))
                other_neighbors.append((pos, length))
        previous.append((pos, length, neighbors))
    return result


def _target_match(seq, ref, alt, rate):
    """A short-window match may veto confidence but never increase child support."""
    if not seq:
        return False
    distance = edlib.align(seq, alt)["editDistance"]
    return (
        distance / len(seq) <= rate
        and distance <= edlib.align(seq, ref)["editDistance"]
    )


def _deletion_support(reads, ref, alt, rate, parent):
    alt_reads, targets, rescued, unresolved = [], [], [], []
    ref_count = 0
    uncertain_targets = []
    trim = FLANK - JUNCTION_FLANK
    phase = defaultdict(Counter)
    for read in reads:
        name, seq = read["name"], read["sequence"]
        d_alt = edlib.align(seq, alt)["editDistance"]
        d_ref = edlib.align(seq, ref)["editDistance"]
        if d_alt <= d_ref and d_alt / len(seq) <= rate:
            targets.append(name)
            if d_ref - d_alt >= 10:
                alt_reads.append(read)
        elif parent and _target_match(
            read["junction"], ref[trim:-trim], alt[trim:-trim], rate
        ):
            targets.append(name)
            rescued.append(name)
        elif d_alt - d_ref >= 10 and d_ref / len(seq) <= rate:
            ref_count += 1
            hp, ps = read.get("HP"), read.get("PS")
            if isinstance(hp, int) and hp in (1, 2) and isinstance(ps, int) and ps >= 0:
                phase[ps][hp] += 1
        else:
            unresolved.append(name)
            if d_ref - d_alt >= 10:
                uncertain_targets.append(name)
    support = dict(
        depth=len(reads),
        alt_specific=len(alt_reads),
        ref_specific=ref_count,
        target_names=targets,
        alt_names=[r["name"] for r in alt_reads],
        alt_strands=dict(
            Counter("reverse" if r["reverse"] else "forward" for r in alt_reads)
        ),
    )
    if parent:
        support.update(
            informative_depth=ref_count + len(targets),
            unresolved_names=unresolved,
            unresolved_target_names=uncertain_targets,
            breakpoint_target_names=rescued,
            reference_by_phase_set={
                str(ps): dict(counts) for ps, counts in phase.items()
            },
        )
    return support, alt_reads


def _distinct_child_evidence(alt_reads, alt, other):
    """Compare child molecules to competing deletions on the same reference window."""
    unique = []
    for read in alt_reads:
        seq = read["sequence"]
        distance = edlib.align(seq, alt)["editDistance"]
        if all(
            edlib.align(seq, template)["editDistance"] - distance >= 10
            for template in other
        ):
            unique.append(read)
    return unique


def review_deletion(job, *, equivalent_junctions=False):
    """Compare one exact C3 interval to reference and deletion templates."""
    calls, reference, bams, rate, family_id = job
    calls = list(calls)
    groups = list(group_calls(calls, minimum=30).values())
    if len(groups) != 1 or len(groups[0]) != len(calls):
        raise ValueError("Expected one reference deletion cluster")
    first = calls[0]
    chrom, pos0, length = first["chrom"], first["pos0"], first["length"]
    start = pos0 + 1
    end = start + length
    left = start - FLANK
    right = end + FLANK
    record_ids = sorted({rid for call in calls for rid in call["record_ids"]})
    result = dict(
        event_id=f"{first['sample']}.C3ONLY.{chrom}.{start}.{end}.DEL",
        sample=first["sample"],
        family_id=family_id,
        chrom=chrom,
        start=start,
        end=end,
        type="DEL",
        parent_placement_check=pending_checks(),
        delta=-length,
        variant_class="de_novo_indel" if length < 50 else "de_novo_SV",
        basis="REFERENCE",
        branches=["C3_ONLY_REFERENCE_ALLELE"],
        c3_event_ids=[call["event_id"] for call in calls],
        c3_record_ids=record_ids,
        compatible_local_event_ids=sorted(
            {
                link
                for call in calls
                for link in call.get("compatible_local_event_ids", [])
            }
        ),
        audit_flags=sorted(
            {flag for call in calls for flag in call.get("audit_flags", [])}
        ),
    )
    if result["compatible_local_event_ids"]:
        result["audit_flags"].append("POSSIBLE_LOCAL_DUPLICATE")
    with indexed_fasta(reference) as fasta:
        if (
            left < 0
            or chrom not in fasta.references
            or right > fasta.get_reference_length(chrom)
        ):
            result["audit_flags"].append("REFERENCE_INTERVAL_UNAVAILABLE")
            result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
            return result
        validate_trio(
            bams, first["sample"], rate, chrom, fasta.get_reference_length(chrom)
        )
        for call in calls:
            allele = (call.get("alt", "<DEL>") or "").upper()
            reference_bases = (call.get("ref", "N") or "").upper()
            position = call["pos0"]
            if (
                position < 0
                or position + 1 + call["length"] > fasta.get_reference_length(chrom)
                or not reference_bases
                or (
                    allele == "<DEL>"
                    and len(reference_bases) not in (1, call["length"] + 1)
                )
                or (
                    reference_bases != "N"
                    and fasta.fetch(
                        chrom, position, position + len(reference_bases)
                    ).upper()
                    != reference_bases
                )
                or (
                    allele != "<DEL>"
                    and (
                        len(allele) != 1
                        or not reference_bases.startswith(allele)
                        or len(reference_bases) - 1 != call["length"]
                    )
                )
            ):
                result["audit_flags"].append("DELETION_REPRESENTATION_UNRESOLVED")
                result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
                return result
        ref = fasta.fetch(chrom, left, right).upper()
    alt = ref[: start - left] + ref[end - left :]
    result["reference_allele"] = ref
    result["child_sequence"] = alt
    result["trid"] = f"C3ONLY_{chrom}_{start}_{end}"
    if len(ref) != length + 2 * FLANK or set(ref) - set("ACGT"):
        result["audit_flags"].append("REFERENCE_ALLELE_UNRESOLVED")
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        return result
    full_reads = {}
    supports = {}
    flags = result["audit_flags"]
    for role in ("C", "F", "M"):
        parent = role != "C"
        reads = spanning_reads(
            bams[role],
            chrom,
            left,
            right,
            junction=(start - JUNCTION_FLANK, end + JUNCTION_FLANK) if parent else None,
        )
        full_reads[role] = reads
        supports[role], alt_reads = _deletion_support(reads, ref, alt, rate, parent)
        if not parent:
            nearby = sorted(
                {
                    tuple(span)
                    for call in calls
                    for span in call.get("nearby_deletions", [])
                }
            )
            if nearby:
                others = [
                    ref[: p + 1 - left] + ref[p + 1 - left + n :] for p, n in nearby
                ]
                unique = _distinct_child_evidence(alt_reads, alt, others)
                result["nearby_deletions"] = nearby
                result["distinct_child_names"] = [r["name"] for r in unique]
                if len(unique) < 3 or len({r["reverse"] for r in unique}) < 2:
                    flags.append("POSSIBLE_C3_DUPLICATE")
    result["flank_recheck"] = supports
    trim = FLANK - JUNCTION_FLANK
    with indexed_fasta(reference) as fasta:
        check_parent_placements(
            result, bams, fasta, rate, full_reads, [(ref[trim:-trim], alt[trim:-trim])]
        )
    for role in ("F", "M"):
        evidence = supports[role]
        audit = result["parent_placement_check"][role]
        # The original local slice of a shifted carrier can look like REF.
        # Do not use it to establish reference or phased coverage.
        excluded = set(audit["shifted_names"] + audit["unresolved_names"])
        if excluded:
            retained = [r for r in full_reads[role] if r["name"] not in excluded]
            clean, _ = _deletion_support(retained, ref, alt, rate, True)
            for key in ("reference_by_phase_set", "ref_specific", "informative_depth"):
                evidence[key] = clean[key]
        if evidence["depth"] >= 10 and evidence["informative_depth"] < 10:
            flags.append("PARENT_INFORMATIVE_DEPTH_LT_MIN")
        if evidence["unresolved_target_names"]:
            flags.append("PARENT_DELETION_SIGNAL_UNRESOLVED")
        blocks = evidence["reference_by_phase_set"].values()
        # HP numbers are comparable only within one PS. Sparse tags are
        # inconclusive; never combine HP1 and HP2 from different blocks.
        usable = [counts for counts in blocks if sum(counts.values()) >= 3]
        if usable and not any(len(counts) == 2 for counts in usable):
            flags.append("PARENT_HAPLOTYPE_COVERAGE_UNRESOLVED")
    if supports["C"]["alt_specific"] < 3:
        flags.append("CHILD_SUPPORT_NOT_REPRODUCED_WITH_FLANKS")
    if min(supports[r]["depth"] for r in ("F", "M")) < 10:
        flags.append("PARENT_FLANK_DEPTH_LT_MIN")
    if any(supports[r]["target_names"] for r in ("F", "M")):
        flags.append("PARENT_TARGET_AFTER_FLANK_RECHECK")
    if any(supports[r]["ref_specific"] < 3 for r in ("F", "M")):
        flags.append("PARENT_REFERENCE_ALLELE_UNRESOLVED")
    if len(supports["C"]["alt_strands"]) < 2:
        flags.append("SINGLE_STRAND_SUPPORT")
    if chrom.removeprefix("chr") not in {str(i) for i in range(1, 23)}:
        flags.append("PLOIDY_NOT_VALIDATED")
    if not flags and equivalent_junctions:
        from .trio_equivalence import check_equivalent_parents

        check_equivalent_parents(result, reference, bams, rate)
    result["audit_flags"] = sorted(set(flags))
    if not flags:
        result["tier"] = "HIGH_CONFIDENCE_CANDIDATE"
    elif set(flags) & {
        "PARENT_FLANK_DEPTH_LT_MIN",
        "PARENT_TARGET_AFTER_FLANK_RECHECK",
        "PARENT_REFERENCE_ALLELE_UNRESOLVED",
        "PLOIDY_NOT_VALIDATED",
    }:
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    else:
        result["tier"] = "REVIEW_REQUIRED"
    return result
