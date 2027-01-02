"""Candidate hypotheses from TRGT allele lengths, not mean read differences."""

import csv
import json
from pathlib import Path

import pysam

from .trio_vcf import (
    bam_input_paths,
    encode_info_value,
    staged_outputs,
    validate_output_paths,
)

SIGNAL_COLUMNS = {
    "chrom",
    "start",
    "end",
    "trid",
    "denovo_status",
    "index",
    "child_AL",
    "father_AL",
    "mother_AL",
    "allele_origin",
}


def allele_hypotheses(row, minimum=50):
    """Return child-minus-parent allele-length hypotheses for a TRGT TSV row.

    Required fields are denovo_status, index, child_AL, father_AL, mother_AL and
    allele_origin. Child index and BAM AL tags are zero-based; F:1/M:1 parent
    indices are one-based. '?' tests both parents; F:?/M:? test that parent's
    alleles. A positive minimum is inclusive and defaults to 50 bp.
    """
    if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 1:
        raise ValueError("minimum must be a positive integer")
    if not row["denovo_status"].startswith("Y:"):
        return []
    locus = row.get("trid", "<unknown locus>")
    child_index = int(row["index"])
    children = row["child_AL"].split(",")
    if not 0 <= child_index < len(children):
        raise ValueError(f"{locus}: child allele index does not exist: {child_index}")
    child = int(children[child_index])
    origin = row["allele_origin"]
    unresolved = origin in ("?", "F:?", "M:?")
    parents = []
    for tag, field in [("F", "father_AL"), ("M", "mother_AL")]:
        for index, value in enumerate(row[field].split(","), 1):
            if origin not in ("?", f"{tag}:?", f"{tag}:{index}"):
                continue
            parents.append((tag, index, int(value)))
    if child < 0 or any(length < 0 for _, _, length in parents):
        raise ValueError(f"{locus}: negative allele length")
    if not parents:
        raise ValueError(f"{locus}: parent allele index does not exist: {origin}")
    return [
        dict(
            parent=tag,
            parent_index=index,
            child_index=child_index,
            parent_length=length,
            child_length=child,
            delta=child - length,
            origin_resolved=not unresolved,
        )
        for tag, index, length in parents
        if abs(child - length) >= minimum
    ]


def build_candidates(signal, spanning_bam, output, audit, minimum=50, indexed=False):
    """Write parental-relative hypotheses and JSONL audit from TRGT TSV/BAM.

    TSV columns are SIGNAL_COLUMNS, with zero-based half-open start/end.
    BAM TR identifies the locus and AL the zero-based child allele. Unique
    QNAMEs are counted once. indexed=True requires a coordinate-sorted indexed
    BAM and fetches candidate intervals; False scans the BAM sequentially.
    REF=N denotes an unknown anchor base, not a reference-resolved allele.
    """
    spanning_bam = Path(spanning_bam)
    validate_output_paths([signal, *bam_input_paths(spanning_bam)], [output, audit])
    loci_by_id = {}
    candidates = {}
    with open(signal) as source:
        reader = csv.DictReader(source, delimiter="\t")
        missing = SIGNAL_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"{signal}: missing TSV columns: {', '.join(sorted(missing))}"
            )
        if len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"{signal}: duplicate TSV columns")
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{signal}:{reader.line_num}: malformed TSV row")
            hypotheses = allele_hypotheses(row, minimum)
            if not hypotheses:
                continue
            start, end = int(row["start"]), int(row["end"])
            if not 0 <= start < end <= 2**31 - 1:
                raise ValueError(f"{row['trid']}: invalid catalog interval")
            locus = (row["chrom"], start, end)
            if (
                not row["trid"].strip()
                or loci_by_id.setdefault(row["trid"], locus) != locus
            ):
                raise ValueError(f"{signal}: empty or inconsistent TRID {row['trid']}")
            key = (row["trid"], int(row["index"]))
            if key in candidates:
                raise ValueError(f"duplicate allele: {key}")
            candidates[key] = (row, hypotheses, set())
    with pysam.AlignmentFile(spanning_bam) as bam:
        contigs = list(zip(bam.references, bam.lengths))

        def selected_reads():
            if not indexed:
                yield from bam.fetch(until_eof=True)
                return
            if not bam.has_index():
                raise ValueError(f"{spanning_bam}: indexed=True requires a BAM index")
            loci = {key[0]: value[0] for key, value in candidates.items()}
            for trid, row in loci.items():
                for read in bam.fetch(
                    row["chrom"], max(0, int(row["start"]) - 1), int(row["end"])
                ):
                    if read.has_tag("TR") and read.get_tag("TR") == trid:
                        yield read

        for read in selected_reads():
            if read.is_unmapped or not read.has_tag("TR") or not read.has_tag("AL"):
                continue
            key = (read.get_tag("TR"), int(read.get_tag("AL")))
            if key in candidates:
                candidates[key][2].add(read.query_name)
    with staged_outputs(output, audit) as (staged_output, staged_audit):
        with staged_output.open("w") as out, staged_audit.open("w") as log:
            out.write("##fileformat=VCFv4.2\n##source=minisv_parent_delta_hypotheses\n")
            for chrom, length in contigs:
                out.write(f"##contig=<ID={chrom},length={length}>\n")
            for typ in ("INS", "DEL"):
                out.write(
                    f'##ALT=<ID={typ},Description="Parent-relative {typ} hypothesis">\n'
                )
            for name, number, typ, desc in [
                ("SVTYPE", "1", "String", "Parent-relative hypothesis type"),
                ("SVLEN", "1", "Integer", "Child minus parental allele length"),
                ("END", "1", "Integer", "POS for INS, catalog end for DEL"),
                (
                    "MINISV_TR_START",
                    "1",
                    "Integer",
                    "Zero-based inclusive catalog start",
                ),
                ("MINISV_TR_END", "1", "Integer", "Zero-based exclusive catalog end"),
                ("TRID", "1", "String", "Percent-encoded repeat catalog identifier"),
                (
                    "RNAMES",
                    ".",
                    "String",
                    "Individually percent-encoded molecule identifiers",
                ),
                ("SUPPORT", "1", "Integer", "Unique allele read count"),
                ("DELTA_BASIS", "1", "String", "Coordinate semantics"),
                ("PARENT_ALLELE", "1", "String", "Candidate parental allele"),
                ("ORIGIN_RESOLVED", "1", "Integer", "Origin assigned by TRGT"),
                (
                    "MINISV_INFO_ENCODING",
                    "1",
                    "String",
                    "TRID and RNAMES encoding scheme",
                ),
            ]:
                out.write(
                    f'##INFO=<ID={name},Number={number},Type={typ},Description="{desc}">\n'
                )
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            count = 0
            for key, (row, hypotheses, names) in sorted(candidates.items()):
                chrom, start, stop = loci_by_id[key[0]]
                for hyp in hypotheses:
                    count += 1
                    sid = f"TRGT.ALDELTA.{count}"
                    log.write(
                        json.dumps(
                            dict(
                                id=sid,
                                trid=key[0],
                                chrom=chrom,
                                start=start,
                                end=stop,
                                **hyp,
                                reads=len(names),
                                status="CANDIDATE" if names else "NO_READS",
                            )
                        )
                        + "\n"
                    )
                    if not names:
                        continue
                    typ = "INS" if hyp["delta"] > 0 else "DEL"
                    pos = start + 1
                    end = pos if typ == "INS" else stop
                    encoded_names = ",".join(
                        encode_info_value(name) for name in sorted(names)
                    )
                    info = (
                        f"SVTYPE={typ};SVLEN={hyp['delta']};END={end};TRID={encode_info_value(key[0])};"
                        f"MINISV_TR_START={start};MINISV_TR_END={stop};"
                        f"RNAMES={encoded_names};SUPPORT={len(names)};"
                        f"DELTA_BASIS=PARENT_ALLELE;PARENT_ALLELE={hyp['parent']}:{hyp['parent_index']};"
                        f"ORIGIN_RESOLVED={int(hyp['origin_resolved'])};MINISV_INFO_ENCODING=percent"
                    )
                    out.write(
                        f"{row['chrom']}\t{pos}\t{sid}\tN\t<{typ}>\t.\tPASS\t{info}\n"
                    )
