"""Audit parental target sequences without treating absent split evidence as negative."""
import re
from collections import defaultdict

import pysam


def segment(chrom, pos, strand, cigar, mapq):
    if (
        not chrom
        or strand not in ("+", "-")
        or not str(pos).isdigit()
        or not str(mapq).isdigit()
        or not 20 <= int(mapq) < 255
        or not cigar
        or not re.fullmatch(
            r"(?:[1-9]\d*H)?(?:[1-9]\d*S)?(?:[1-9]\d*[MIDNP=X])+(?:[1-9]\d*S)?(?:[1-9]\d*H)?",
            cigar,
        )
    ):
        return None
    parts = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    length = sum(n for n, op in parts if op in "MISH=X")
    leading = 0
    for n, op in parts:
        if op not in "SH":
            break
        leading += n
    aligned = sum(n for n, op in parts if op in "MI=X")
    reference = sum(n for n, op in parts if op in "MDN=X")
    if sum(n for n, op in parts if op in "M=X") < 100:
        return None
    qstart, qend = leading, leading + aligned
    if strand == "-":
        qstart, qend = length - qend, length - qstart
    return dict(
        chrom=chrom,
        start=int(pos),
        end=int(pos) + reference,
        strand=strand,
        qstart=qstart,
        qend=qend,
        length=length,
    )


def endpoint_match(s, endpoint):
    chrom, boundary, side = endpoint
    edge = s["end"] if side == "L" else s["start"]
    if s["chrom"] != chrom or abs(edge - boundary) > 50:
        return None
    toward = (side == "L") == (s["strand"] == "+")
    return (s["qend"] if toward else s["qstart"], toward)


def supplementary_segments(tag):
    """Skip invalid SA entries without losing other alignments on this read."""
    if not isinstance(tag, str):
        return
    for item in tag.rstrip(";").split(";"):
        fields = item.split(",")
        if len(fields) != 6:
            continue
        chrom, pos, strand, cigar, mq, nm = fields
        if not all(v.isascii() and v.isdigit() and len(v) <= 10 for v in (pos, mq, nm)):
            continue
        yield chrom, int(pos) - 1, strand, cigar, int(mq)


def complete_junctions(event):
    def key(pair):
        return tuple(sorted(tuple(ep) for ep in pair))

    expected = [key(p) for p in event["junctions"]]
    observed = [key(j["endpoints"]) for j in event["junction_evidence"]]
    required = {"INV": 2, "DUP": 1, "BND": 1}.get(event["type"])
    return required == len(expected) == len(set(expected)) and sorted(
        expected
    ) == sorted(observed)


def evidence(bam, pair, support):
    names = set(support["alt_names"])
    anchors = {r["name"]: r["junction_centers"] for r in support["alt_reads"]}
    reverse = {r["name"]: r["reverse"] for r in support["alt_reads"]}
    segments = defaultdict(dict)
    sequences = {}
    ambiguous = set()
    observed = set()
    with pysam.AlignmentFile(bam) as source:
        for chrom, boundary, _ in pair:
            for r in source.fetch(chrom, max(0, boundary - 250), boundary + 250):
                if r.query_name not in names:
                    continue
                observed.add(r.query_name)
                if (
                    r.is_secondary
                    or r.is_duplicate
                    or r.is_qcfail
                    or not 20 <= r.mapping_quality < 255
                    or r.is_unmapped
                ):
                    continue
                if not r.is_supplementary and r.query_sequence:
                    length = r.infer_read_length()
                    if sequences.setdefault(r.query_name, length) != length:
                        ambiguous.add(r.query_name)
                items = [
                    (
                        chrom,
                        r.reference_start,
                        "-" if r.is_reverse else "+",
                        r.cigarstring,
                        r.mapping_quality,
                        "BAM",
                    )
                ]
                if r.has_tag("SA"):
                    items.extend(
                        (*args, "SA")
                        for args in supplementary_segments(r.get_tag("SA"))
                    )
                for c, pos, strand, cigar, mq, origin in items:
                    s = segment(c, pos, strand, cigar, mq)
                    if s is None:
                        continue
                    key = (c, pos, strand, cigar)
                    if key not in segments[r.query_name]:
                        segments[r.query_name][key] = dict(
                            s, cigar=cigar, mapq=int(mq), origins=[]
                        )
                    if origin not in segments[r.query_name][key]["origins"]:
                        segments[r.query_name][key]["origins"].append(origin)
    rows = []
    for name in sorted(names):
        parts = list(segments[name].values())
        matches = []
        for a in parts:
            for b in parts:
                x, y = endpoint_match(a, pair[0]), endpoint_match(b, pair[1])
                if (
                    x
                    and y
                    and a != b
                    and name not in ambiguous
                    and sequences.get(name) == a["length"]
                    and ("BAM" in a["origins"] or "BAM" in b["origins"])
                    and a["length"] == b["length"]
                    and x[1] != y[1]
                    and x[1] != reverse[name]
                    and abs(x[0] - y[0]) <= 50
                    and any(
                        max(abs(q - x[0]), abs(q - y[0])) <= 50 for q in anchors[name]
                    )
                ):
                    matches.append(
                        dict(
                            first=a,
                            second=b,
                            query_gap=abs(x[0] - y[0]),
                            both_bam="BAM" in a["origins"] and "BAM" in b["origins"],
                        )
                    )
        rows.append(
            dict(
                name=name,
                observed=name in observed,
                topology_pass=bool(matches),
                both_bam=any(m["both_bam"] for m in matches),
                segments=parts,
                matches=matches,
                reason="TOPOLOGY_SUPPORTED"
                if matches
                else "NO_ELIGIBLE_SEGMENTS"
                if not parts
                else "NO_MATCHING_ENDPOINT_PAIR",
            )
        )
    supported = {r["name"] for r in rows if r["topology_pass"]}
    directions = {r["reverse"] for r in support["alt_reads"] if r["name"] in supported}
    bam_names = {r["name"] for r in rows if r["both_bam"]}
    bam_directions = {
        r["reverse"] for r in support["alt_reads"] if r["name"] in bam_names
    }
    return dict(
        sequence_support=len(names),
        topology_support=len(supported),
        topology_names=sorted(supported),
        directions=sorted(directions),
        strong=len(supported) >= 3 and len(directions) == 2,
        both_bam_support=len(bam_names),
        both_bam_strong=len(bam_names) >= 3 and len(bam_directions) == 2,
        molecules=rows,
    )


def review_parent_topology(event, bams):
    reviews = []
    for junction in event["junction_evidence"]:
        reviews.append(
            dict(
                endpoints=junction["endpoints"],
                parents={
                    role: evidence(
                        bams[role], junction["endpoints"], junction["support"][role]
                    )
                    for role in ("F", "M")
                },
            )
        )
    complete = complete_junctions(event) and not any(
        j["support"][role].get("unresolved_names")
        for j in event["junction_evidence"]
        for role in "FM"
    )
    strong = [
        role
        for role in ("F", "M")
        if complete and reviews and all(j["parents"][role]["strong"] for j in reviews)
    ]
    corroborated = [
        role
        for role in strong
        if all(j["parents"][role]["both_bam_strong"] for j in reviews)
    ]
    any_topology = any(
        j["parents"][role]["topology_support"] for j in reviews for role in ("F", "M")
    )
    has_sequence = any(
        j["parents"][role]["sequence_support"] for j in reviews for role in ("F", "M")
    )
    classification = (
        "INCOMPLETE_PARENT_TOPOLOGY_REVIEW"
        if not complete or not reviews
        else "NO_PARENT_TARGET_SEQUENCE_OBSERVED"
        if not has_sequence
        else "PARENT_STRUCTURAL_JUNCTIONS_SUPPORTED"
        if strong
        else "LIMITED_OR_PARTIAL_PARENT_TOPOLOGY"
        if any_topology
        else "PARENT_SEQUENCE_ONLY_UNRESOLVED"
    )
    return dict(
        event_id=event["event_id"],
        sample=event["sample"],
        type=event["type"],
        classification=classification,
        strong_parents=strong,
        bam_corroborated_parents=corroborated,
        junctions=reviews,
        previous_tier=event["tier"],
        previous_flags=event["audit_flags"],
        interpretation="Parent-supported adjacency; full haplotype transmission/copy number not independently certified"
        if strong
        else "Missing split topology does not establish parental absence or a false sequence match",
    )
