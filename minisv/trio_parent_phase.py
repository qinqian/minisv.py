"""Optional transfer of parental phase observations, prior to family discovery."""

import hashlib
import json
import sqlite3
from collections import Counter
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam

from .trio_phase_tags import phase_pair
from .trio_pipeline import validate
from .trio_repeat_alleles import molecule_id
from .trio_vcf import bam_input_paths, validate_output_paths


def _groups(bam, sample):
    groups = bam.header.to_dict().get("RG", [])
    ids = {r.get("ID") for r in groups}
    if (
        not ids
        or not all(ids)
        or len(ids) != len(groups)
        or any(r.get("SM") != sample for r in groups)
    ):
        raise ValueError(f"Expected one sample in BAM read groups: {sample}")
    return ids


def _key(read):
    # A CCS and a subread cannot independently authorize conflicting HP tags.
    return json.dumps(molecule_id(read.query_name))


def _identity(read, groups):
    cigar = read.cigartuples
    if (
        read.flag & 0xF04
        or not 20 <= read.mapping_quality < 255
        or not read.query_sequence
        or not cigar
        or not read.query_name
        or read.query_name == "*"
        or read.reference_id < 0
        or read.reference_start < 0
        or read.reference_end > read.header.get_reference_length(read.reference_name)
        or any(op not in (0, 1, 2, 4, 7, 8) or n <= 0 for op, n in cigar)
        or any(op == 4 for op, _ in cigar[1:-1])
        or not any(op in (0, 7, 8) for op, _ in cigar)
    ):
        return None
    tags = [(v, t) for k, v, t in read.get_tags(with_value_type=True) if k == "RG"]
    if len(tags) > 1 or (tags and tags[0][1] != "Z"):
        return None
    group = tags[0][0] if tags else None
    if group is None and len(groups) == 1:
        group = next(iter(groups))
    if group not in groups:
        return None
    return (
        read.query_name,
        group,
        read.reference_name,
        read.reference_start,
        read.reference_end,
        read.is_reverse,
        hashlib.sha256(read.get_forward_sequence().encode("ascii")).hexdigest(),
    )


def _index_source(db, source, groups, counts):
    # Use a disposable disk index: refined alignments need not be sorted.
    db.execute(
        "CREATE TABLE reads (id TEXT PRIMARY KEY, data TEXT, seen INTEGER DEFAULT 0)"
    )
    for read in source:
        if read.is_secondary or read.is_supplementary or not read.query_name:
            continue
        tags = phase_pair(read)
        identity = _identity(read, groups) if tags else None
        data = json.dumps([identity, tags]) if identity else None
        counts["source_primary"] += 1
        db.execute(
            "INSERT INTO reads(id, data) VALUES (?, ?) "
            "ON CONFLICT(id) DO UPDATE SET data=NULL",
            (_key(read), data),
        )


def _copy(db, original, groups, dest, counts):
    for read in original:
        if read.has_tag("HP") or read.has_tag("PS"):
            raise ValueError(
                "Original BAM already has HP or PS; refusing to mix phases"
            )
        counts["records"] += 1
        identity = _identity(read, groups)
        # Count every primary occurrence of a donor molecule before
        # eligibility. Low MAPQ and aliases must not hide a second primary.
        row = None
        if read.query_name and not (read.is_secondary or read.is_supplementary):
            key = _key(read)
            row = db.execute(
                "SELECT data, seen FROM reads WHERE id=?", (key,)
            ).fetchone()
            if row and row[0]:
                if row[1]:
                    raise ValueError("Duplicate target molecule in original BAM")
                db.execute("UPDATE reads SET seen=1 WHERE id=?", (key,))
        if identity:
            if row and row[0]:
                expected, (hp, ps) = json.loads(row[0])
                if list(identity) == expected:
                    read.set_tag("HP", hp)
                    read.set_tag("PS", ps)
                    counts["tagged"] += 1
                else:
                    counts["mismatch"] += 1
            else:
                counts["unavailable_or_ambiguous"] += 1
        else:
            counts["ineligible"] += 1
        dest.write(read)
    if not counts["tagged"]:
        raise ValueError("No compatible phased molecules")


def _transfer(member, phased, output, scratch):
    sample = member["sample"]
    counts = Counter()
    with (
        pysam.AlignmentFile(member["bam"], require_index=True) as original,
        pysam.AlignmentFile(phased) as source,
        closing(sqlite3.connect(scratch)) as db,
    ):
        if not original.is_bam or not source.is_bam:
            raise ValueError("Expected BAM input")
        left = _groups(original, sample)
        right = _groups(source, sample)
        if (
            original.references != source.references
            or original.lengths != source.lengths
        ):
            raise ValueError("Incompatible reference dictionaries")
        for a, b in zip(original.header.to_dict()["SQ"], source.header.to_dict()["SQ"]):
            if a.get("M5") and b.get("M5") and a["M5"] != b["M5"]:
                raise ValueError("Reference checksum mismatch")
        _index_source(db, source, right, counts)
        with pysam.AlignmentFile(output, "wb", template=original) as dest:
            _copy(db, original, left, dest, counts)
    pysam.index(str(output))
    return dict(
        sample=sample,
        original=str(Path(member["bam"]).resolve()),
        phased=str(phased.resolve()),
        counts=dict(counts),
    )


def prepare_phase(manifest, output, father_phased=None, mother_phased=None):
    """Create a fresh manifest; never relabel a cache computed on other BAMs."""
    sources = {
        k: Path(v)
        for k, v in (("father", father_phased), ("mother", mother_phased))
        if v
    }
    if not sources:
        raise ValueError("Provide --father-phased and/or --mother-phased")
    config = json.loads(Path(manifest).read_text())
    for child in config["children"]:
        child.pop("local_directory", None)
    validate(config, recompute_local=True)
    members = [config["father"], config["mother"], *config["children"]]
    files = [Path(m["bam"]) for m in members] + list(sources.values())
    if len({(p.stat().st_dev, p.stat().st_ino) for p in files}) != len(files):
        raise ValueError("Distinct original and phase source BAMs required")
    output = Path(output).absolute()
    targets = {role: output / f"{role}.bam" for role in sources}
    validate_output_paths(
        [manifest, *(path for bam in files for path in bam_input_paths(bam))],
        [
            output / "family.json",
            output / "phase.json",
            *(
                path
                for bam in targets.values()
                for path in (bam, Path(str(bam) + ".bai"))
            ),
        ],
    )
    if output.exists() or output.is_symlink():
        raise FileExistsError(f"Use a new output directory: {output}")
    report = dict(manifest=str(Path(manifest).resolve()), parents={})
    with TemporaryDirectory(dir=output.parent, prefix=".minisv-phase-") as tmp:
        stage = Path(tmp)
        for role, phased in sources.items():
            bam = stage / targets[role].name
            with TemporaryDirectory(dir=stage) as scratch:
                report["parents"][role] = _transfer(
                    config[role], phased, bam, Path(scratch) / "tags.db"
                )
            config[role]["bam"] = str(bam)
        validate(config)
        for role, target in targets.items():
            config[role]["bam"] = str(target)
        (stage / "phase.json").write_text(json.dumps(report, indent=2))
        (stage / "family.json").write_text(json.dumps(config, indent=2))
        stage.rename(output)
    return report
