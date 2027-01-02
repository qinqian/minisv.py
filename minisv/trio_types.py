"""Type-aware candidate normalization and explicit pending structural review."""


from .trio_vcf import (
    explicit_tr_interval,
    parse_info,
    staged_outputs,
    validate_output_paths,
)


def normalize_record(fields, *, source=None):
    fields = list(fields)
    if len(fields) < 8 or not fields[1].isdigit() or int(fields[1]) < 1:
        raise ValueError("Malformed VCF record or position")
    info = parse_info(fields[7], f"{source or 'VCF'}: record {fields[2]}")
    if "," in fields[4]:
        raise ValueError("Expected a biallelic record")
    typ = info.get("SVTYPE", "").upper()
    if typ in ("", "."):
        alt = fields[4]
        typ = (
            "BND"
            if "[" in alt or "]" in alt
            else (
                alt[1:-1].upper() if alt.startswith("<") and alt.endswith(">") else "."
            )
        )
    info["SVTYPE"] = typ
    try:
        explicit_tr_interval(info, int(fields[1]) - 1)
    except ValueError as exc:
        raise ValueError(f"{source or 'VCF'}: record {fields[2]}: {exc}") from exc
    if typ == "TRA":
        # Preserve the original representation; a TRA alias alone does not
        # establish a valid paired BND junction or orientation.
        return fields, info, None, "UNSUPPORTED_TRA_REPRESENTATION"
    if typ not in ("INS", "DEL", "INV", "DUP", "BND"):
        return fields, info, None, "UNSUPPORTED_SVTYPE"
    if typ == "BND":
        flags = [x for x in fields[7].split(";") if x and x != "." and "=" not in x]
        fields[7] = ";".join(flags + [f"{k}={v}" for k, v in info.items()])
        return fields, info, None, None
    try:
        raw_length = info.get("SVLEN", "0")
        length = 0 if raw_length == "." else int(raw_length)
        if typ in ("DUP", "INV") and length and info.get("END") not in (None, "."):
            if int(info["END"]) - int(fields[1]) != abs(length):
                return fields, info, None, "CONFLICTING_END_AND_SVLEN"
        if not length and typ in ("DEL", "DUP", "INV"):
            length = int(info.get("END", fields[1])) - int(fields[1])
            if length <= 0:
                return fields, info, None, "UNRESOLVED_SVLEN"
        if not length:
            return fields, info, None, "UNRESOLVED_SVLEN"
    except ValueError:
        return fields, info, None, "INVALID_SVLEN_OR_END"
    if typ == "DEL" and info.get("DELTA_BASIS", "REFERENCE") == "REFERENCE":
        length = -abs(length)
    info["SVLEN"] = str(length)
    flags = [x for x in fields[7].split(";") if x and "=" not in x]
    fields[7] = ";".join(flags + [f"{k}={v}" for k, v in info.items()])
    return fields, info, abs(length), None


def partition_for_review(source_path, destination, pending_path, *, append=True):
    """Retain unsupported records with provenance; return supported record count."""
    import shutil
    from pathlib import Path

    validate_output_paths([source_path], [destination, pending_path])
    with staged_outputs(destination, pending_path) as (target, pending):
        if append and Path(pending_path).is_file():
            shutil.copyfile(pending_path, pending)
        return _partition(source_path, target, pending)


def _partition(source_path, destination, pending_path):
    import gzip
    import json

    opener = gzip.open if str(source_path).endswith(".gz") else open
    count = 0
    with opener(source_path, "rt") as source, open(destination, "w") as target, open(
        pending_path, "a"
    ) as pending:
        for line in source:
            if line.startswith("#"):
                target.write(line)
                continue
            if not line.strip():
                continue
            fields, info, length, error = normalize_record(
                line.rstrip().split("\t"), source=source_path
            )
            if fields[6] not in ("PASS", "."):
                continue
            if error or info["SVTYPE"] not in ("INS", "DEL"):
                pending.write(
                    json.dumps(
                        dict(
                            id=fields[2],
                            type=info["SVTYPE"],
                            source=str(source_path),
                            status=error or "PENDING_TYPE_SPECIFIC_REVIEW",
                            original_record=line.rstrip(),
                            reason=error or "STRUCTURAL_JUNCTION_REVIEW",
                        )
                    )
                    + "\n"
                )
            else:
                target.write("\t".join(fields) + "\n")
                count += 1
    return count


def mate_source(record, info):
    return (record.get("source"), info.get("MINISV_SOURCE_INDEX"))
