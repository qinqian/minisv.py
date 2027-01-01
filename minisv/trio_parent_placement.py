"""Veto-only parental checks shared by the F04 insertion and deletion reviewers."""
from collections import defaultdict

import edlib
import pysam

from .trio_locus import query_interval
from .trio_repeat_alleles import molecule_id

FLANK = 200
JUNCTION_FLANK = 50


def pending_checks():
    return {role: dict(status="SKIPPED") for role in "FM"}


def project_sequence(read, interval):
    """Slice BAM SEQ in reference orientation using forward-molecule coordinates."""
    lo, hi = interval
    if read.is_reverse:
        lo, hi = read.query_length - hi, read.query_length - lo
    return read.query_sequence[lo:hi].upper()


def _sequence(read, left, right):
    interval = query_interval(read, left, right, 0)
    if interval is None:
        return ""
    seq = project_sequence(read, interval)
    return "" if set(seq) - set("ACGT") else seq


def unique_reads(path, chrom, left, right):
    """Fetch primary alignments spanning this interval, once per molecule."""
    with pysam.AlignmentFile(path, "rb", require_index=True) as source:
        return unique_spanning(source.fetch(chrom, left, right), left, right)


def unique_spanning(records, left, right, *, unresolved=None):
    """Resolve duplicate primary names separately for each tested interval."""
    by_name = {}
    for read in records:
        name = read.query_name
        if not name or name == "*" or not 20 <= read.mapping_quality < 255:
            continue
        if unresolved is not None and not read.query_length:
            # Missing SEQ is not an observation of the reference allele.
            if (
                not read.is_unmapped
                and not read.is_secondary
                and not read.is_supplementary
                and not read.is_duplicate
                and not read.is_qcfail
                and read.reference_start <= left
                and read.reference_end is not None
                and read.reference_end >= right
                and read.cigartuples
                and not any(op == 5 for op, _ in read.cigartuples)
            ):
                unresolved[name] = "missing_sequence"
            continue
        if query_interval(read, left, right, 0) is not None:
            if unresolved is not None and name in by_name:
                unresolved[name] = "duplicate_primary"
            by_name[name] = read if name not in by_name else None
    return {name: read for name, read in by_name.items() if read is not None}


def _placements(read, start, end, length):
    """CIGAR proposes spans only. A nearby gap is not evidence of inheritance."""
    pos = read.reference_start
    gap = 1 if start == end else 2
    for op, n in read.cigartuples:
        if op == gap and pos != start and length <= 2 * n and n <= 2 * length:
            yield min(start, pos), max(end, pos if gap == 1 else pos + n)
        if op in (0, 2, 3, 7, 8):
            pos += n


def _distance(a, b):
    return edlib.align(a, b)["editDistance"]


def _templates(fasta, chrom, event, left, right):
    start, end, inserted = event
    ref = fasta.fetch(chrom, left, right).upper()
    return ref, ref[: start - left] + inserted + ref[end - left :]


def _compare_span(parent, children, fasta, event, span, rate):
    """Compare actual molecules on the same reference interval, not gap strings."""
    lo, hi = span
    windows = defaultdict(set)
    for child in children:
        # The sides need not have the same amount of aligned sequence.
        left = max(lo - JUNCTION_FLANK, parent.reference_start, child.reference_start)
        right = min(hi + JUNCTION_FLANK, parent.reference_end, child.reference_end)
        if left > lo or right < hi:
            continue
        seq = _sequence(child, left, right)
        if seq:
            windows[left, right].add(seq)
    if not windows:
        # An unrelated parental gap far beyond the child molecule is not
        # evidence for this event. A plausible match still needs a child.
        left = max(lo - JUNCTION_FLANK, parent.reference_start)
        right = min(hi + JUNCTION_FLANK, parent.reference_end)
        seq = _sequence(parent, left, right)
        ref, alt = _templates(fasta, parent.reference_name, event, left, right)
        if seq and not set(ref) - set("ACGT"):
            distance = _distance(seq, alt)
            if distance > rate * len(seq) or distance > _distance(seq, ref):
                return "NEGATIVE"
        return "INCONCLUSIVE"
    outcome = "INCONCLUSIVE"
    ambiguous = False
    for (left, right), seqs in windows.items():
        seq = _sequence(parent, left, right)
        ref, alt = _templates(fasta, parent.reference_name, event, left, right)
        if not seq or set(ref) - set("ACGT"):
            continue
        dp = _distance(seq, ref)
        # The two molecules can share another variant far from the target.
        # Require the parent itself to favor the candidate over REF, too.
        parent_alt = _distance(seq, alt)
        for child in seqs:
            dc = _distance(child, alt)
            if dc > rate * len(child) or _distance(child, ref) - dc < 10:
                continue
            outcome = "NEGATIVE"
            shared = _distance(seq, child)
            if shared <= rate * min(len(seq), len(child)) and dp - shared >= 10:
                if dp - parent_alt >= 10 and parent_alt <= rate * len(seq):
                    return "MATCH"
                if parent_alt - dp < 10:
                    ambiguous = True
    return "INCONCLUSIVE" if ambiguous else outcome


def _audit_one(reads, full_names, targets, children, fasta, event, rate, backgrounds):
    start, end, inserted = event
    left, right = start - JUNCTION_FLANK, end + JUNCTION_FLANK
    short, shifted, unresolved = [], [], []
    for name, read in reads.items():
        if name in targets:
            continue
        if name not in full_names:
            seq = _sequence(read, left, right)
            if not seq:
                unresolved.append(name)
                continue
            distance = min(_distance(seq, alt) for ref, alt in backgrounds)
            if distance <= rate * len(seq) and distance <= min(
                _distance(seq, ref) for ref, alt in backgrounds
            ):
                short.append(name)
                continue
        outcomes = set()
        for span in _placements(read, start, end, end - start + len(inserted)):
            outcomes.add(_compare_span(read, children, fasta, event, span, rate))
            if "MATCH" in outcomes:
                shifted.append(name)
                break
        if "INCONCLUSIVE" in outcomes and "MATCH" not in outcomes:
            unresolved.append(name)
    if short or shifted or targets:
        status = "MATCH"
    elif unresolved or not reads or not children:
        status = "INCONCLUSIVE"
    else:
        status = "NEGATIVE"
    return dict(
        status=status,
        short_names=short,
        shifted_names=shifted,
        unresolved_names=unresolved,
        full_names=sorted(targets),
    )


def check_parent_placements(result, bams, fasta, rate, full_reads, backgrounds):
    """Audit short junctions and shifted placements without increasing support."""
    start, end = result["start"], result["end"]
    chrom = result["chrom"]
    left, right = start - JUNCTION_FLANK, end + JUNCTION_FLANK
    inserted = ""
    if start == end:
        inserted = result["child_sequence"][FLANK:-FLANK]
    event = start, end, inserted
    support = result["flank_recheck"]
    child_names = set(support["C"]["alt_names" if end > start else "specific_names"])
    # Also applies to precomputed C3. Keep the original observations for
    # vetoes, but never allow aliases to establish independent depth.
    for rows in full_reads.values():
        if len({molecule_id(r["name"]) for r in rows}) != len(rows):
            result["audit_flags"].append("NONINDEPENDENT_MOLECULES")
            break
    child_reads = unique_reads(bams["C"], chrom, left, right)
    children = [r for name, r in child_reads.items() if name in child_names]
    for role in "FM":
        issues = {}
        with pysam.AlignmentFile(bams[role], "rb", require_index=True) as src:
            reads = unique_spanning(
                src.fetch(chrom, left, right), left, right, unresolved=issues
            )
        names = {r["name"] for r in full_reads[role]}
        targets = set(support[role]["target_names"])
        audit = _audit_one(
            reads, names, targets, children, fasta, event, rate, backgrounds
        )
        if issues:
            audit["unresolved_names"] = sorted(
                set(audit["unresolved_names"]) | issues.keys()
            )
            if audit["status"] == "NEGATIVE":
                audit["status"] = "INCONCLUSIVE"
        result["parent_placement_check"][role] = audit
        flags = result["audit_flags"]
        if audit["shifted_names"]:
            flags.append("SHIFTED_PARENT_SUPPORT")
        if audit["short_names"]:
            flags.append("SHORT_JUNCTION_PARENT_SUPPORT")
        if audit["unresolved_names"] or audit["status"] == "INCONCLUSIVE":
            flags.append("PLACEMENT_CHECK_INCONCLUSIVE")
