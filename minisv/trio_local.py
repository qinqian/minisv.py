"""Sequence comparisons for catalog-anchored trio loci; no truth-directed scoring."""
import csv
import hashlib
import itertools
import json
import re
import tempfile
from array import array
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

import edlib
import pysam

from .trio_locus import query_interval
from .trio_phase_tags import phase_pair


@contextmanager
def new_directory(output):
    """Publish a complete batch on success. Never reuse an existing directory."""
    out = Path(output)
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir()
        yield stage
        stage.rename(out)


def validate_bams(sources):
    files = [Path(sources[role]) for role in "CFM"]
    if any(a.samefile(b) for a, b in itertools.combinations(files, 2)):
        raise ValueError("Distinct BAM files required for trio members")


def full_read_evidence(bam, chrom, start, end, models, min_mapq=20, *, sample=None):
    """Reference-CIGAR projection is diagnostic and can be ambiguous in repeats."""
    if (
        isinstance(min_mapq, bool)
        or not isinstance(min_mapq, int)
        or not 0 <= min_mapq < 255
    ):
        raise ValueError("Expected 0 <= min_mapq < 255")
    rows = []
    seen, ambiguous = set(), set()
    with pysam.AlignmentFile(str(bam)) as source:
        samples = {
            g["SM"] for g in source.header.to_dict().get("RG", []) if g.get("SM")
        }
        if sample and samples and samples != {sample}:
            raise ValueError(f"{bam}: BAM sample mismatch for {sample}")
        for read in source.fetch(chrom, max(0, start - 100), end + 100):
            if not read.query_name or not min_mapq <= read.mapping_quality < 255:
                continue
            if query_interval(read, start, end, 50) is None:
                continue
            interval = query_interval(read, start, end, 0)
            if interval is None:
                continue
            if read.query_name in seen:
                ambiguous.add(read.query_name)
                continue
            seq = read.get_forward_sequence()[interval[0] : interval[1]]
            if read.is_reverse:
                seq = seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
            if not seq:
                continue
            distances = {
                key: edlib.align(seq, value, mode="NW", task="distance")["editDistance"]
                for key, value in models.items()
            }
            best = min(distances.values())
            hp, ps = phase_pair(read) or (None, None)
            rows.append(
                dict(
                    name=read.query_name,
                    length=len(seq),
                    reverse=read.is_reverse,
                    hp=hp,
                    ps=ps,
                    mapq=read.mapping_quality,
                    best_distance=best,
                    best_models=[k for k, v in distances.items() if v == best],
                    distances=distances,
                )
            )
            seen.add(read.query_name)
    return [row for row in rows if row["name"] not in ambiguous]


def edit_summary(child, parent):
    result = edlib.align(child, parent, mode="NW", task="path")
    counts = Counter()
    for length, op in re.findall(r"(\d+)([=XID])", result["cigar"] or ""):
        counts[op] += int(length)
    return dict(
        distance=result["editDistance"],
        delta=len(child) - len(parent),
        cigar=result["cigar"],
        operations=dict(counts),
    )


def load_alleles(vcf, sample, chrom, start, end, trid, *, parent=False):
    """Read one left-anchored TRGT record for the zero-based interval [start, end)."""
    with pysam.VariantFile(str(vcf)) as source:
        records = [
            r
            for r in source.fetch(chrom, max(0, start - 1), end)
            if r.info.get("TRID") == trid
        ]
        if len(records) != 1:
            raise ValueError(f"{sample}: expected one record for {trid}")
        r = records[0]
        if r.pos != start or r.stop != end or set(r.filter) - {"PASS"}:
            raise ValueError(f"{sample}: filtered or mismatched interval for {trid}")
        if sample not in r.samples:
            raise ValueError(f"{sample}: sample missing in {vcf}")
        data = r.samples[sample]
        gt = list(data.get("GT") or ())
        lengths = list(data.get("AL") or ())
        indices = [i for i in gt if i is not None]
        if any(i < 0 or i >= len(r.alleles) for i in indices):
            raise ValueError(f"{sample}: invalid genotype index at {trid}")
        called = [r.alleles[i].upper() for i in indices]
        if any(
            not seq.startswith(r.ref[0].upper()) or set(seq) - set("ACGT")
            for seq in called
        ):
            raise ValueError(f"{sample}: expected concrete anchored alleles at {trid}")
        sequences = [seq[1:] for seq in called]
        # AL may be length-ordered even when GT is phased. For an incomplete
        # parent, compare only observed copies. Never fill an uncalled GT slot.
        observed = list(map(len, sequences))
        complete = (
            len(gt) == len(indices) == len(lengths) == 2
            and None not in lengths
            and sorted(observed) == sorted(lengths)
        )
        if not parent and not complete:
            raise ValueError(
                f"{sample}: complete, consistent diploid GT and AL required at {trid}"
            )
        alleles = []
        for index, length in enumerate(lengths if complete else observed):
            choices = sorted({seq for seq in sequences if len(seq) == length})
            alleles.append(
                dict(
                    index=index,
                    length=length,
                    sequences=choices,
                    sequence_mapping_unique=len(choices) == 1,
                )
            )
        return dict(
            sample=sample, gt=gt, al=lengths, alleles=alleles, reference=r.ref.upper()
        )


def read_evidence(bam, chrom, start, end, trid, models):
    """Summarize trimmed TRGT reads separately from full-read support."""
    rows = []
    seen, ambiguous = set(), set()
    with pysam.AlignmentFile(str(bam)) as source:
        for read in source.fetch(chrom, max(0, start - 1), end):
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.is_duplicate
                or read.is_qcfail
                or not read.has_tag("TR")
                or read.get_tag("TR") != trid
                or not read.has_tag("FL")
            ):
                continue
            if read.query_name in seen:
                ambiguous.add(read.query_name)
                continue
            offsets = read.get_tag("FL")
            if (
                not isinstance(offsets, (tuple, list, array))
                or len(offsets) != 2
                or any(not isinstance(x, int) for x in offsets)
            ):
                continue
            left, right = offsets
            seq = read.query_sequence
            if not seq or min(left, right) < 0 or left + right >= len(seq):
                continue
            # TRGT's trimmed spanning reads carry reference-oriented sequence.
            # Reverse records need an explicit tag convention before use.
            if read.is_reverse:
                continue
            seq = seq[left : len(seq) - right if right else len(seq)]
            distances = {
                key: edlib.align(seq, value, mode="NW", task="distance")["editDistance"]
                for key, value in models.items()
            }
            best = min(distances.values())
            rows.append(
                dict(
                    name=read.query_name,
                    allele_label=read.get_tag("AL") if read.has_tag("AL") else None,
                    mapq=read.mapping_quality,
                    length=len(seq),
                    best_distance=best,
                    best_models=[k for k, v in distances.items() if v == best],
                    distances=distances,
                )
            )
            seen.add(read.query_name)
    return [row for row in rows if row["name"] not in ambiguous]


def compare_locus(directory, child, chrom, start, end, trid, father, mother):
    """Enumerate diploid transmissions using explicit family identifiers."""
    validate_family(child, father, mother)
    if not chrom or not trid or start < 1 or end <= start:
        raise ValueError("Expected an anchored, nonempty catalog interval")
    directory = Path(directory)
    family = {
        role: load_alleles(
            directory / f"{s}.sorted.vcf.gz",
            s,
            chrom,
            start,
            end,
            trid,
            parent=role in ("F", "M"),
        )
        for role, s in [("F", father), ("M", mother), ("C", child)]
    }
    if len({item["reference"] for item in family.values()}) != 1:
        raise ValueError("Trio VCF reference alleles disagree")
    models = {}
    for role, sample in family.items():
        for allele in sample["alleles"]:
            for version, seq in enumerate(allele["sequences"]):
                models[f'{role}{allele["index"]}.{version}'] = seq
    pairs = []
    for c, cs in models.items():
        if not c.startswith("C"):
            continue
        for p, ps in models.items():
            if p.startswith("C"):
                continue
            pairs.append(dict(child=c, parent=p, **edit_summary(cs, ps)))
    transmissions = []
    child_groups = [[k for k in models if k.startswith(f"C{i}.")] for i in range(2)]
    called_sequences = {models[key] for group in child_groups for key in group}
    scores = {(pair["child"], pair["parent"]): pair for pair in pairs}
    for c0, c1 in itertools.product(*child_groups):
        # Same-length heterozygotes have two label permutations, never two copies of one sequence.
        if len(called_sequences) > 1 and models[c0] == models[c1]:
            continue
        for f in [k for k in models if k.startswith("F")]:
            for m in [k for k in models if k.startswith("M")]:
                for paternal, maternal in [(c0, c1), (c1, c0)]:
                    fp = scores[paternal, f]
                    mp = scores[maternal, m]
                    transmissions.append(
                        dict(
                            paternal_child=paternal,
                            father=f,
                            maternal_child=maternal,
                            mother=m,
                            total_edit_distance=fp["distance"] + mp["distance"],
                            paternal_delta=fp["delta"],
                            maternal_delta=mp["delta"],
                        )
                    )
    transmissions.sort(key=lambda x: x["total_edit_distance"])
    reads = {
        role: read_evidence(
            directory / f'{s["sample"]}.spanning.sorted.bam',
            chrom,
            start,
            end,
            trid,
            models,
        )
        for role, s in family.items()
    }
    return dict(
        child=child,
        trid=trid,
        chrom=chrom,
        start=start,
        end=end,
        family=family,
        models=models,
        pairs=pairs,
        transmissions=transmissions,
        reads=reads,
        interpretation="edit-distance ranking is a diagnostic, not a phased inheritance verdict",
    )


def file_component(value):
    if (
        not isinstance(value, str)
        or not value.strip()
        or value != value.strip()
        or value in (".", "..")
        or any(x in value for x in ("/", "\\", "\0", ":"))
    ):
        raise ValueError(f"Invalid file component: {value!r}")
    return value


def local_filename(trid, child=None):
    """Keep long catalog IDs intact inside JSON but bound the filename in bytes."""
    stem = file_component(trid)
    if child is not None:
        stem = f"{file_component(child)}.{stem}"
    # Reserve the digest namespace so a literal TRID cannot alias a long one.
    if len(stem.encode()) > 250 or re.fullmatch(r"minisv-long-[a-f0-9]{64}", stem):
        stem = "minisv-long-" + hashlib.sha256(stem.encode()).hexdigest()
    return f"{stem}.json"


def validate_family(child, father, mother):
    names = [file_component(s) for s in (child, father, mother)]
    if len(set(names)) != 3:
        raise ValueError("Three distinct family identifiers required")


def _rows(path, required):
    with open(path) as source:
        reader = csv.DictReader(source, delimiter="\t")
        header = reader.fieldnames or []
        if not set(required) <= set(header) or len(set(header)) != len(header):
            raise ValueError(f"{path}: expected unique columns including {required}")
        for row in reader:
            if None in row or any(not row[k] or not row[k].strip() for k in required):
                raise ValueError(f"{path}:{reader.line_num}: incomplete row")
            yield row


def run_loci(directory, loci, output, bam_manifest=None):
    """Publish one new directory of per-locus JSON after every input succeeds."""
    bams = {}
    if bam_manifest is not None:
        for row in _rows(bam_manifest, ("sample", "bam")):
            sample = file_component(row["sample"])
            if sample in bams:
                raise ValueError(f"Duplicate BAM sample: {sample}")
            bams[sample] = str(Path(row["bam"]).resolve(strict=True))
    columns = ("child", "father", "mother", "chrom", "start", "end", "trid")
    with new_directory(output) as stage:
        for row in _rows(loci, columns):
            child, father, mother, chrom, start, end, trid = (row[k] for k in columns)
            validate_family(child, father, mother)
            path = stage / local_filename(trid, child)
            if path.exists():
                raise ValueError(f"Duplicate locus output: {path.name}")
            start, end = int(start), int(end)
            result = compare_locus(
                directory, child, chrom, start, end, trid, father, mother
            )
            result["source_directory"] = str(directory)
            if bam_manifest is not None:
                members = {"C": child, "F": father, "M": mother}
                missing = set(members.values()) - bams.keys()
                if missing:
                    raise ValueError(f"Missing BAM samples: {sorted(missing)}")
                sources = {role: bams[name] for role, name in members.items()}
                validate_bams(sources)
                result["source_bams"] = sources
                result["full_reads"] = {
                    role: full_read_evidence(
                        bam, chrom, start, end, result["models"], sample=members[role]
                    )
                    for role, bam in sources.items()
                }
            with path.open("x") as target:
                json.dump(result, target, indent=2)
        if not any(stage.iterdir()):
            raise ValueError("No loci supplied")
