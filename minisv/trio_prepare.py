"""Merge prepared caller records and allele-specific TRGT hypotheses."""

import gzip
import json
import re
import tempfile
from pathlib import Path

from .trio_alleles import build_candidates
from .trio_types import normalize_record
from .trio_vcf import bam_input_paths, read_names, validate_output_paths


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def prepare_candidates(child, config, output):
    """Merge biallelic candidate VCFs and optional indexed TRGT hypotheses.

    child accepts candidate_vcf/candidate_vcfs, or trgt_signal plus sample.
    config accepts minimum_variant_length (inclusive, default 50),
    minimum_candidate_reads (unique molecules, default 2), and trgt_directory.
    TRGT requires <sample>.spanning.sorted.bam with an index. Caller records
    require biallelic records; INS/DEL require RNAMES; INS requires one integer SVLEN,
    DEL/DUP/INV can derive length from END, and BND has no length requirement.
    SUPPORT, if given, must match unique names. Type normalization and exclusions
    are recorded in candidate_preparation_audit.jsonl. Malformed INS records
    raise with file/record context before any
    result is published. output accepts a directory Path or string. Input
    aliases are rejected, including hard links. The merged VCF is sorted.
    """
    output = Path(output)
    minimum = config.get("minimum_variant_length", 50)
    minimum_reads = config.get("minimum_candidate_reads", 2)
    for name, value in [
        ("minimum_variant_length", minimum),
        ("minimum_candidate_reads", minimum_reads),
    ]:
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{name} must be a positive integer")
    paths = list(child.get("candidate_vcfs", []))
    if child.get("candidate_vcf"):
        paths.insert(0, child["candidate_vcf"])
    inputs = list(paths)
    generated = [
        "all_candidates.vcf",
        "candidate_summary.json",
        "candidate_preparation_audit.jsonl",
    ]
    if child.get("trgt_signal"):
        spanning = (
            Path(config["trgt_directory"]) / f'{child["sample"]}.spanning.sorted.bam'
        )
        inputs.extend([child["trgt_signal"], *bam_input_paths(spanning)])
        generated.extend(["trgt_allele_hypotheses.vcf", "allele_audit.jsonl"])
    if not inputs:
        raise ValueError("No candidate input files")
    validate_output_paths(inputs, [output / name for name in generated])
    with tempfile.TemporaryDirectory(
        prefix=".minisv-prepare-", dir=output
    ) as temporary:
        stage = Path(temporary)
        if child.get("trgt_signal"):
            hypotheses = stage / "trgt_allele_hypotheses.vcf"
            build_candidates(
                child["trgt_signal"],
                str(spanning),
                hypotheses,
                stage / "allele_audit.jsonl",
                minimum=minimum,
                indexed=True,
            )
            paths.append(str(hypotheses))
        headers, counts, records, audit_rows = {}, [], [], []
        for index, path in enumerate(paths):
            count = 0
            with open_text(path) as source:
                for line_number, line in enumerate(source, 1):
                    if line.startswith("#"):
                        if line.startswith(
                            ("##INFO=", "##FILTER=", "##contig=", "##ALT=")
                        ):
                            match = re.search(r"(?:<|,)ID=([^,>]+)", line)
                            if not match:
                                raise ValueError(
                                    f"{path}:{line_number}: structured VCF header requires ID"
                                )
                            headers.setdefault(
                                (line.split("=", 1)[0], match[1]), line.rstrip() + "\n"
                            )
                        continue
                    if not line.strip():
                        continue
                    fields = line.rstrip("\r\n").split("\t")
                    context = f"{path}:{line_number} record {fields[2] if len(fields) > 2 else '?'}"
                    if len(fields) < 8:
                        raise ValueError(
                            f"{context}: expected at least eight VCF columns"
                        )
                    info = dict(
                        item.split("=", 1)
                        for item in fields[7].split(";")
                        if "=" in item
                    )
                    if fields[6] in ("PASS", ".") and (
                        "," in fields[4]
                        or (
                            info.get("SVTYPE", "").upper() == "INS"
                            and not re.fullmatch(r"[+-]?\d+", info.get("SVLEN", ""))
                        )
                    ):
                        raise ValueError(
                            f"{context}: biallelic record requires one integer SVLEN"
                        )
                    fields, info, length, reason = normalize_record(fields)
                    names = read_names(info)
                    structural = info["SVTYPE"] in ("INV", "DUP", "BND")
                    if (
                        fields[6] in ("PASS", ".")
                        and not structural
                        and "SUPPORT" in info
                        and (
                            not info["SUPPORT"].isdigit()
                            or int(info["SUPPORT"]) != len(names)
                        )
                    ):
                        raise ValueError(
                            f"{context}: SUPPORT must equal the unique RNAMES count"
                        )
                    if fields[6] not in ("PASS", "."):
                        reason = "EXCLUDED_INPUT_FILTER"
                    elif reason is None and length is not None and length < minimum:
                        reason = "BELOW_MINIMUM_LENGTH"
                    elif (
                        reason is None and not structural and len(names) < minimum_reads
                    ):
                        reason = "INSUFFICIENT_READ_NAMES"
                    audit_rows.append(
                        dict(
                            path=str(
                                output / Path(path).name
                                if index == len(paths) - 1 and child.get("trgt_signal")
                                else path
                            ),
                            id=fields[2],
                            type=info.get("SVTYPE"),
                            status=reason or "RETAINED",
                            original_record=line.rstrip(),
                        )
                    )
                    if reason:
                        continue
                    fields = fields[:8]
                    if "MINISV_SOURCE_INDEX" in info or "MINISV_ORIGINAL_ID" in info:
                        raise ValueError(
                            f"{context}: reserved source metadata in input"
                        )
                    if structural:
                        fields[7] += (
                            f";MINISV_SOURCE_INDEX={index};MINISV_ORIGINAL_ID="
                            + fields[2]
                        )
                    fields[2] = f"SOURCE{index}.{count + 1}.{fields[2]}"
                    records.append(fields)
                    count += 1
            summary_path = (
                output / "trgt_allele_hypotheses.vcf"
                if index == len(paths) - 1 and child.get("trgt_signal")
                else path
            )
            counts.append(dict(path=str(summary_path), records=count))
        contig_order = {
            name: index
            for index, (kind, name) in enumerate(headers)
            if kind == "##contig"
        }
        records.sort(
            key=lambda fields: (
                contig_order.get(fields[0], len(headers)),
                fields[0],
                int(fields[1]),
            )
        )
        combined = stage / "all_candidates.vcf"
        with combined.open("w") as target:
            target.write("##fileformat=VCFv4.2\n")
            target.writelines(headers.values())
            if ("##INFO", "MINISV_SOURCE_INDEX") not in headers:
                target.write(
                    '##INFO=<ID=MINISV_SOURCE_INDEX,Number=1,Type=Integer,Description="Input VCF ordinal for mate links">\n'
                )
            if ("##INFO", "MINISV_ORIGINAL_ID") not in headers:
                target.write(
                    '##INFO=<ID=MINISV_ORIGINAL_ID,Number=1,Type=String,Description="Original caller record ID for mate links">\n'
                )
            target.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for fields in records:
                target.write("\t".join(fields) + "\n")
        (stage / "candidate_summary.json").write_text(
            json.dumps(
                dict(
                    inputs=counts,
                    total_records=len(records),
                    minimum_variant_length=minimum,
                    minimum_candidate_reads=minimum_reads,
                ),
                indent=2,
            )
        )
        (stage / "candidate_preparation_audit.jsonl").write_text(
            "".join(json.dumps(row) + "\n" for row in audit_rows)
        )
        for name in generated:
            (stage / name).replace(output / name)
    return str(output / "all_candidates.vcf")
