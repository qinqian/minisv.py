"""Emit native candidates from a BED catalog and indexed trio reads."""
import os
import re
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import pysam

from .trio_c3_only import indexed_fasta
from .trio_tr_adaptive import models, rank
from .trio_tr_neighbors import neighbors
from .trio_tr_reads import observations, project, seeds, usable_alignment
from .trio_tr_vcf import MAX_VCF_INT, header, read_native, record


def peaks(hist, span):
    # Adjacent observations, not distance from the smallest read in a cluster.
    # Guard against bridging unrelated modes via a maximum spread.
    groups = []
    for x, n in sorted(hist.items()):
        error = min(32, max(10, round((span + x) * 0.035)))
        if (
            not groups
            or x - groups[-1][-1] > error
            or x - groups[-1][0] > max(48, 3 * error)
        ):
            groups.append([])
        groups[-1].extend([x] * n)
    return [round(median(g)) for g in groups if len(g) >= 2]


def signals(f, m, c, span):
    if not (c and (f or m)):
        return [], []
    if (
        max(max(c) - min(h) for h in (f, m) if h) < 26
        and max(max(h) - min(c) for h in (f, m) if h) < 26
    ):
        return [], []
    exact = seeds(f, m, c)
    parents = peaks(f, span) + peaks(m, span)
    broad = [
        x
        for x in peaks(c, span)
        if parents
        and min(abs(x - y) for y in parents) >= 20
        and max(abs(x - y) for y in parents) >= 26
    ]
    return exact, broad


def histogram(bam, chrom, a, b):
    """Coarse read lengths only. Independent molecule checks follow nomination."""
    counts = Counter()
    if a < 100:
        return counts
    for r in bam.fetch(chrom, a, b):
        if not usable_alignment(r, a, b):
            continue
        left, right = project(r, a - 32, b + 32)
        counts[right - left - (b - a + 64)] += 1
    return counts


def discover(ref, bams, chrom, a, b):
    old, broad = signals(*(histogram(bams[r], chrom, a, b) for r in "FMC"), b - a)
    if not (old or broad):
        return
    rows = {r: observations(bams[r], ref, chrom, a, b) for r in "FMC"}
    primary = rank({r: models(group) for r, group in rows.items()})
    shifts = old + broad
    retained = [
        x
        for x in primary
        if any(
            abs(x["size"] - (b - a + 64) - z)
            <= max(10, min(40, round(0.035 * x["size"])))
            for z in shifts
        )
    ]
    route = "adaptive" if retained else "supplement"
    for event in retained or neighbors(rows, shifts, b - a + 64):
        yield dict(event, chrom=chrom, start=a, end=b, route=route)


def intervals(path, ref):
    seen = set()
    with Path(path).open() as stream:
        for i, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            try:
                c, left, right, *_ = line.split()
                if not re.fullmatch("[0-9]+", left) or not re.fullmatch(
                    "[0-9]+", right
                ):
                    raise ValueError("expected decimal BED coordinates")
                a, b = int(left), int(right)
                if (
                    not re.fullmatch(r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2])", c)
                    or not 1 <= a < b <= min(MAX_VCF_INT, ref.get_reference_length(c))
                    or (c, a, b) in seen
                ):
                    raise ValueError("expected a unique anchored autosomal interval")
            except (KeyError, ValueError) as error:
                raise ValueError(
                    f"{path}:{i} invalid native catalog interval"
                ) from error
            seen.add((c, a, b))
            yield c, a, b
    if not seen:
        raise ValueError(f"{path} contains no intervals")


def prepare(config, sample, catalog, output):
    """Scan supplied callable intervals and exclusively publish a new plain VCF."""
    from .trio_pipeline import validate

    validate(config, structural_only=True)
    children = {c["sample"]: c for c in config["children"]}
    if sample not in children or not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
        raise ValueError(f"Invalid native child {sample}")
    target = Path(output)
    if target.suffix != ".vcf" or target.exists() or target.is_symlink():
        raise ValueError(f"Expected an unused .vcf path: {output}")
    members = (config["father"], config["mother"], children[sample])
    parents = tuple(m["sample"] for m in members[:2])
    with ExitStack() as stack:
        ref = stack.enter_context(indexed_fasta(config["reference"]))
        bams = {
            r: stack.enter_context(pysam.AlignmentFile(m["bam"], require_index=True))
            for r, m in zip("FMC", members, strict=True)
        }
        lines = []
        for c, a, b in intervals(catalog, ref):
            for event in discover(ref, bams, c, a, b):
                line = record(ref, sample, len(lines), dict(event, sample=sample))
                lines.append((c, a, line))
        with TemporaryDirectory(dir=target.parent) as tmp:
            stage = Path(tmp) / "native.vcf"
            with stage.open("x") as out:
                for h in header(ref, sample, parents):
                    print(h, file=out)
                for _, _, line in sorted(lines, key=lambda item: item[:2]):
                    print(line, file=out)
            read_native(stage, config["reference"], sample, parents)
            os.link(stage, target)
    return len(lines)
