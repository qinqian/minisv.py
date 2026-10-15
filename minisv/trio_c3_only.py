"""Reference-allele review of C3 calls without a compatible catalog event."""

from collections import Counter, defaultdict
from pathlib import Path

import edlib
import pysam

from .trio_local import validate_bams
from .trio_locus import query_interval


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


def spanning_reads(bam, chrom, left, right):
    """Collect unambiguous primary molecules in reference orientation."""
    rows = {}
    with pysam.AlignmentFile(bam, "rb", require_index=True) as source:
        for read in source.fetch(chrom, left, right):
            name = read.query_name
            if not name or name == "*" or not 20 <= read.mapping_quality < 255:
                continue
            interval = query_interval(read, left, right, 0)
            if interval is None:
                continue
            if name in rows:
                rows[name] = None
                continue
            lo, hi = interval
            # BAM stores SEQ in reference orientation, including for reverse reads.
            if read.is_reverse:
                lo, hi = read.query_length - hi, read.query_length - lo
            rows[name] = None
            sequence = read.query_sequence[lo:hi].upper()
            if sequence and not set(sequence) - set("ACGT"):
                rows[name] = dict(name=name, reverse=read.is_reverse, sequence=sequence)
    return [row for row in rows.values() if row is not None]


def group_calls(rows, minimum=50):
    """Cluster reference deletions and suppress clusters linked to local events."""
    if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 30:
        raise ValueError("Minimum length must be an integer of at least 30 bp")
    by_chrom = defaultdict(list)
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
        by_chrom[(row["sample"], row["chrom"])].append(row)
    groups = {}
    for (sample, chrom), calls in by_chrom.items():
        clusters = []
        for call in sorted(calls, key=lambda x: (x["pos0"], -x["length"])):
            start, end = call["pos0"] + 1, call["pos0"] + 1 + call["length"]
            match = next(
                (
                    cluster
                    for cluster in clusters
                    if abs(start - cluster[0]["pos0"] - 1) <= 20
                    and abs(end - cluster[0]["pos0"] - 1 - cluster[0]["length"]) <= 20
                    and min(call["length"], cluster[0]["length"])
                    / max(call["length"], cluster[0]["length"])
                    >= 0.8
                ),
                None,
            )
            if match is None:
                clusters.append([call])
            else:
                match.append(call)
        for cluster in clusters:
            if not any(call.get("compatible_local_event_ids") for call in cluster):
                representative = cluster[0]
                groups[
                    (sample, chrom, representative["pos0"], representative["length"])
                ] = cluster
    return groups


def review_deletion(job):
    """Compare one unlinked C3 cluster to reference and deletion templates."""
    calls, reference, bams, rate, family_id = job
    groups = list(group_calls(calls, minimum=30).values())
    if len(groups) != 1 or len(groups[0]) != len(calls):
        raise ValueError("Expected one unlinked reference deletion cluster")
    calls = groups[0]
    first = calls[0]
    chrom, pos0, length = first["chrom"], first["pos0"], first["length"]
    start = pos0 + 1
    end = start + length
    left = max(0, start - 200)
    right = end + 200
    record_ids = sorted({rid for call in calls for rid in call["record_ids"]})
    result = dict(
        event_id=f"{first['sample']}.C3ONLY.{chrom}.{start}.{end}.DEL",
        sample=first["sample"],
        family_id=family_id,
        chrom=chrom,
        start=start,
        end=end,
        type="DEL",
        delta=-length,
        variant_class="de_novo_indel" if length < 50 else "de_novo_SV",
        basis="REFERENCE",
        branches=["C3_ONLY_REFERENCE_ALLELE"],
        c3_event_ids=[call["event_id"] for call in calls],
        c3_record_ids=record_ids,
        audit_flags=sorted(
            {flag for call in calls for flag in call.get("audit_flags", [])}
        ),
    )
    with indexed_fasta(reference) as fasta:
        if (
            start < 200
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
    if len(ref) != length + 400 or set(ref) - set("ACGT"):
        result["audit_flags"].append("REFERENCE_ALLELE_UNRESOLVED")
        result["tier"] = "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        return result
    supports = {}
    for role, bam in bams.items():
        reads = spanning_reads(bam, chrom, left, right)
        alt_reads = []
        targets = []
        ref_count = 0
        for read in reads:
            seq = read["sequence"]
            d_alt = edlib.align(seq, alt)["editDistance"]
            d_ref = edlib.align(seq, ref)["editDistance"]
            if d_alt <= d_ref and d_alt / len(seq) <= rate:
                targets.append(read["name"])
                if d_ref - d_alt >= 10:
                    alt_reads.append(read)
            if d_alt - d_ref >= 10 and d_ref / len(seq) <= rate:
                ref_count += 1
        supports[role] = dict(
            depth=len(reads),
            alt_specific=len(alt_reads),
            ref_specific=ref_count,
            target_names=targets,
            alt_names=[r["name"] for r in alt_reads],
            alt_strands=dict(
                Counter("reverse" if r["reverse"] else "forward" for r in alt_reads)
            ),
        )
    result["flank_recheck"] = supports
    flags = result["audit_flags"]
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
