"""Associate parental assembly evidence with a candidate's interval on a read."""
import csv
import gzip
import re
from collections import Counter, defaultdict
from contextlib import ExitStack

import pysam

from .filtercaller import parse_msvasm_withtype
from .trio_repeat_alleles import molecule_id
from .trio_vcf import (
    bam_input_paths,
    decode_info_value,
    encode_info_value,
    read_names,
    staged_outputs,
    validate_output_paths,
)
from .type import simple_type


def query_interval(read, start, end, flank=100):
    """Project a fully spanned reference interval to forward molecule coordinates.

    Hard-clipped alignments are not comparable with FASTQ-derived GSV offsets.
    Insertions at interval boundaries are included by walking the CIGAR path.
    """
    left, right = max(0, start - flank), end + flank
    cigar = read.cigartuples
    if (
        read.is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or read.is_duplicate
        or read.is_qcfail
        or not read.query_length
        or not cigar
        or read.reference_start < 0
        or (
            read.header is not None
            and read.reference_id >= 0
            and read.reference_end
            > read.header.get_reference_length(read.reference_name)
        )
        or read.reference_start > left
        or read.reference_end < right
    ):
        return None
    ref, query, points = read.reference_start, 0, []
    aligned = False
    for i, (op, length) in enumerate(cigar):
        if length <= 0:
            return None
        if op in (0, 7, 8):
            aligned = True
            lo, hi = max(left, ref), min(right, ref + length)
            if lo <= hi:
                points.extend((query + lo - ref, query + hi - ref))
            ref += length
            query += length
        elif op == 1:
            if left <= ref <= right:
                points.extend((query, query + length))
            query += length
        elif op in (2, 3):
            if ref <= right and ref + length >= left:
                if op == 3:
                    return None
                points.append(query)
            ref += length
        elif op == 4 and i in (0, len(cigar) - 1):
            query += length
        else:
            return None
    if not aligned or not points or query != read.query_length:
        return None
    lo, hi = min(points), max(points)
    if read.is_reverse:
        lo, hi = read.query_length - hi, read.query_length - lo
    return lo, hi


def matches_interval(evidence, interval, flag, length, max_diff=50, ratio=0.6):
    if interval is None or not (flag & evidence.flag):
        return False
    lo, hi = sorted((evidence.st, evidence.en))
    # Require the complete evidence span, not an incidental overlap.
    if lo < interval[0] or hi > interval[1]:
        return False
    a, b = abs(length), abs(evidence.len)
    if not a or not b:
        return False
    return abs(a - b) <= max_diff or (min(a, b) >= ratio * max(a, b))


def candidate_region(fields, info):
    """VCF POS is one-based; TRID intervals are zero-based catalog coordinates."""
    trid = decode_info_value(info, "TRID")
    pos = int(fields[1]) - 1
    if pos < 0:
        raise ValueError("VCF POS must be positive")
    match = re.fullmatch(re.escape(fields[0]) + r"_(\d+)_(\d+)(?:_.*)?", trid)
    if match:
        start, end = map(int, match.groups())
        if end <= start:
            raise ValueError(f"Invalid catalog interval: {trid}")
        return start, end
    return pos, max(pos + 1, int(info.get("END", fields[1])))


def filter_locus(
    vcf,
    bam,
    gsv,
    output,
    audit,
    min_count=3,
    flank=100,
    min_mapq=20,
    max_diff=50,
    ratio=0.6,
    paf=None,
    equivalence=None,
):
    inputs = [vcf, gsv, *bam_input_paths(bam)]
    if paf:
        inputs.append(paf)
    if equivalence is not None:
        reference = equivalence["reference"]
        inputs.extend([reference, str(reference) + ".fai", str(reference) + ".gzi"])
        for spec in (equivalence.get("parent_haplotype_alignments") or {}).values():
            fasta = spec["fasta"]
            inputs.extend(
                [fasta, str(fasta) + ".fai", str(fasta) + ".gzi", spec["paf"]]
            )
    validate_output_paths(inputs, [output, audit])
    for key, value, lower in (
        ("min_count", min_count, 1),
        ("flank", flank, 0),
        ("min_mapq", min_mapq, 0),
        ("max_diff", max_diff, 0),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value < lower:
            raise ValueError(f"{key} must be an integer >= {lower}")
    if min_mapq >= 255 or isinstance(ratio, bool) or not 0 < ratio <= 1:
        raise ValueError("Expected MAPQ < 255 and 0 < ratio <= 1")
    proof = None
    if equivalence is not None:
        from .trio_equivalence import Equivalence

        proof = Equivalence(equivalence, gsv)
    evidence = parse_msvasm_withtype(gsv)
    aligned = set(evidence)
    if paf:
        paf_open = gzip.open if str(paf).endswith(".gz") else open
        with paf_open(paf, "rt") as source:
            aligned.update(line.split("\t", 1)[0] for line in source if line.strip())
    opener = gzip.open if str(vcf).endswith(".gz") else open
    with ExitStack() as stack:
        result_path, audit_path = stack.enter_context(staged_outputs(output, audit))
        source = stack.enter_context(opener(vcf, "rt"))
        alignments = stack.enter_context(pysam.AlignmentFile(bam))
        out = stack.enter_context(result_path.open("w"))
        stats = stack.enter_context(audit_path.open("w", newline=""))
        writer = csv.DictWriter(
            stats,
            delimiter="\t",
            fieldnames=[
                "id",
                "status",
                "requested_reads",
                "projectable_reads",
                "matching_reads",
                "matching_read_names",
            ]
            + (["route", "original_matches", "sequence_check"] if proof else []),
        )
        writer.writeheader()
        for line in source:
            if line.startswith("#"):
                out.write(line)
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 8:
                raise ValueError(f"{vcf}: malformed VCF row")
            pairs = [x.split("=", 1) for x in fields[7].split(";") if "=" in x]
            info = dict(pairs)
            context = f"{vcf}: record {fields[2]}"
            if len(pairs) != len(info):
                raise ValueError(f"{context}: duplicate INFO field")
            if info.get("SVTYPE") in ("DEL", "INS", "INV", "DUP"):
                raw = info.get("SVLEN", "")
                if (
                    not re.fullmatch(r"[+-]?[0-9]+", raw)
                    or not int(raw)
                    or "," in fields[4]
                ):
                    raise ValueError(
                        f"{context}: biallelic record requires one nonzero integer SVLEN"
                    )
            names = read_names(info)
            typ = info.get("SVTYPE", "")
            intervals = defaultdict(list)
            observed = {}
            supported = set()
            status = (
                "UNKNOWN_MISSING_CONTIG"
                if fields[0] not in alignments.references
                else "UNKNOWN_UNSUPPORTED_TYPE"
            )
            if (
                typ in ("INS", "DEL", "DUP", "INV")
                and fields[0] in alignments.references
            ):
                try:
                    start, end = candidate_region(fields, info)
                except ValueError as exc:
                    raise ValueError(f"{context}: {exc}") from exc
                requested = {molecule_id(n) for n in names}
                multiplicity = Counter()
                for read in alignments.fetch(
                    fields[0], max(0, start - flank), end + flank
                ):
                    name = read.query_name
                    if not name or name == "*" or molecule_id(name) not in requested:
                        continue
                    region = query_interval(read, start, end, flank)
                    if region is None:
                        continue
                    # Count competing primary projections before caller-name
                    # and MAPQ filters. A low-quality alias cannot break a tie.
                    multiplicity[molecule_id(name)] += 1
                    if name in names and min_mapq <= read.mapping_quality < 255:
                        intervals[name].append(region)
                        if proof and typ == "DEL":
                            observed[name] = read
                intervals = {
                    n: v
                    for n, v in intervals.items()
                    if multiplicity[molecule_id(n)] == 1
                }
                observed = {n: r for n, r in observed.items() if n in intervals}
                flag = simple_type(typ, fields[0], fields[0])
                length = int(info["SVLEN"])
                for name, regions in intervals.items():
                    # Multiple primary alignments with the same name are ambiguous.
                    if len(regions) == 1 and any(
                        matches_interval(
                            item, regions[0], flag, length, max_diff, ratio
                        )
                        for item in evidence.get(name, [])
                    ):
                        supported.add(name)
                projectable = sum(len(v) == 1 for v in intervals.values())
                status = (
                    "PASS_LOCUS_EVIDENCE"
                    if len(supported) >= min_count
                    else "UNKNOWN_INSUFFICIENT_PROJECTION"
                    if projectable < min_count
                    else "UNKNOWN_MISSING_PARENT_ALIGNMENT"
                    if any(name not in aligned for name in names)
                    else "FAIL_INSUFFICIENT_LOCUS_EVIDENCE"
                )
            if fields[6] not in (".", "PASS"):
                status = "EXCLUDED_INPUT_FILTER"
            details = {}
            if proof:
                route, checks, previous = "legacy", "", len(supported)
                guarded = status == "PASS_LOCUS_EVIDENCE" and proof.needs_check(
                    fields,
                    info,
                    supported,
                    intervals,
                    min_count,
                    flank,
                    max_diff,
                    ratio,
                )
                if guarded or (
                    status == "FAIL_INSUFFICIENT_LOCUS_EVIDENCE" and typ == "DEL"
                ):
                    extra, checks = proof.prove(
                        fields,
                        info,
                        [
                            r
                            for name, r in observed.items()
                            if len(intervals[name]) == 1
                        ],
                        min_count,
                        flank,
                        max_diff,
                        ratio,
                    )
                    if extra:
                        supported = extra
                        status = "PASS_LOCUS_EVIDENCE"
                        route = "VERIFIED_LEGACY" if guarded else "EXACT_JUNCTION"
                    elif guarded:
                        supported = set()
                        status, route = "FAIL_UNVERIFIED_JUNCTION", "SEQUENCE_HOLD"
                details = dict(
                    route=route, original_matches=previous, sequence_check=checks
                )
            writer.writerow(
                dict(
                    id=fields[2],
                    **details,
                    status=status,
                    requested_reads=len(names),
                    projectable_reads=sum(len(v) == 1 for v in intervals.values()),
                    matching_reads=len(supported),
                    matching_read_names=",".join(
                        encode_info_value(n) for n in sorted(supported)
                    ),
                )
            )
            if status == "PASS_LOCUS_EVIDENCE":
                out.write(line)
