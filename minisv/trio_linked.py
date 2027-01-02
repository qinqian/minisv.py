"""Resolve the transmitted TR allele by flanking markers on the same physical molecules."""

from collections import defaultdict

import numpy as np
import pysam

from .trio_local import full_read_evidence
from .trio_parent_placement import unique_reads
from .trio_repeat_alleles import molecule_id

RATE = 0.08
WING = 10000
MIN_SITES = 2


def possibilities(cache, target):
    """Require exact inheritance of the other child's allele, enumerate both parents."""
    m = cache["models"]
    if (
        any(len({v for k, v in m.items() if k.startswith(r)}) != 2 for r in "CFM")
        or len(m) != 6
    ):
        return []
    result = set()
    for t in cache["transmissions"]:
        pairs = [(t["paternal_child"], t["father"]), (t["maternal_child"], t["mother"])]
        for (c, p), (other, q) in (pairs, pairs[::-1]):
            if c == target and other != target and m[other] == m[q] and m[c] != m[p]:
                result.add((c, p, other, q))
    return sorted(result)


def assignment(obs, role):
    ds = sorted((d, k) for k, d in obs["distances"].items() if k.startswith(role))
    if len(ds) == 2 and ds[0][0] <= RATE * obs["length"] and ds[1][0] - ds[0][0] >= 5:
        return ds[0][1]


def add_read(arr, i, read, left, right):
    """Use only unambiguous aligned bases with Q20 and 5 bp gap buffers."""
    seq = np.frombuffer(read.query_sequence.encode(), dtype=np.uint8)
    qual = np.frombuffer(read.query_qualities, dtype=np.uint8)
    offset = 0
    pos = read.reference_start
    blocks = []
    for op, n in read.cigartuples:
        if op in (7, 8):
            op = 0
        if op == 0 and blocks and blocks[-1][0] == 0:
            blocks[-1] = (0, blocks[-1][1] + n)
        else:
            blocks.append((op, n))
    for op, n in blocks:
        if op in (0, 7, 8):
            a = max(left, pos + 5)
            b = min(right, pos + n - 5)
            if b > a:
                aa = offset + a - pos
                bb = aa + b - a
                q = qual[aa:bb]
                arr[i, a - left : b - left] = np.where(
                    (q >= 20) & (q <= 93), seq[aa:bb], 0
                )
            pos += n
            offset += n
        elif op in (1, 4):
            offset += n
        elif op in (2, 3):
            pos += n
        if pos >= right:
            break


def linked(cache, event, reference):
    c = cache["chrom"]
    s = cache["start"]
    e = cache["end"]
    models = cache["models"]
    with pysam.FastaFile(reference) as ref:
        if s < 200 or e + 200 > ref.get_reference_length(c):
            return {}, []
        left = max(0, s - WING)
        right = min(e + WING, ref.get_reference_length(c))
        pre = ref.fetch(c, s - 200, s).upper()
        post = ref.fetch(c, e, e + 200).upper()
    ext = {k: pre + v + post for k, v in models.items()}
    groups = defaultdict(list)
    specific = set(event["flank_recheck"]["C"]["specific_names"])
    for role in "CFM":
        bam = cache["source_bams"][role]
        raw = unique_reads(bam, c, s - 200, e + 200)
        fresh = full_read_evidence(
            bam, c, s - 200, e + 200, ext, sample=cache["family"][role]["sample"]
        )
        keys = {v["name"]: assignment(v, role) for v in fresh}
        seen = set()
        for row in cache["full_reads"][role]:
            name = row["name"]
            mid = molecule_id(name)
            if mid in seen:
                return {}, []
            seen.add(mid)
            key = assignment(row, role)
            if not key or keys.get(name) != key or name not in raw:
                continue
            if key == event["child_model"] and name not in specific:
                continue
            read = raw[name]
            if (
                not 30 <= read.mapping_quality < 255
                or read.query_qualities is None
                or not read.query_sequence
            ):
                continue
            groups[key].append(read)
    counts = {k: len(groups[k]) for k in models}
    if min(counts.values()) < 3:
        return counts, []
    # Separate paths are supported by disjoint molecules, not by HP numbers across people.
    bases = {}
    for k, reads in groups.items():
        arr = np.zeros((len(reads), right - left), dtype=np.uint8)
        for i, read in enumerate(reads):
            add_read(arr, i, read, left, right)
        arr[:, s - left - 200 : e - left + 200] = 0
        reverse = np.array([v.is_reverse for v in reads])
        depth = np.sum(arr != 0, axis=0)
        base = np.zeros(right - left, dtype=np.uint8)
        for code in b"ACGT":
            hits = arr == code
            n = hits.sum(axis=0)
            ok = (
                (n >= 3)
                & (n * 10 >= depth * 9)
                & hits[reverse].any(axis=0)
                & hits[~reverse].any(axis=0)
            )
            base[ok] = code
        bases[k] = base
    matrix = np.stack(list(bases.values()))
    informative = (matrix.min(axis=0) > 0) & (matrix.max(axis=0) != matrix.min(axis=0))
    sites = []
    for i in np.flatnonzero(informative):
        calls = {k: chr(v[i]) for k, v in bases.items()}
        if len(set(calls.values())) == 2:
            sites.append((int(i + left), calls))
    return counts, sites


def decide(paths, sites):
    # Require direct evidence against every competing transmitted haplotype.
    if len(paths) < 2:
        return None, "UNRESOLVED_MODELS", []

    def agrees(t, b):
        c, p, o, q = t
        return b[c] == b[p] and b[o] == b[q]

    good = [t for t in paths if all(agrees(t, b) for _, b in sites)]
    if not sites:
        return None, "NO_MARKERS", []
    if not good:
        return None, "MENDELIAN_CONFLICT", []
    if len(good) != 1:
        return None, "AMBIGUOUS", []
    t = good[0]
    markers = []
    for u in paths:
        if t == u:
            continue
        positions = [a for a, b in sites if not agrees(u, b)]
        if (
            not positions
            or max(positions) - min(positions) < 50
            or len(positions) < MIN_SITES
        ):
            return None, "TOO_FEW_MARKERS", positions
        markers.extend(positions)
    return t, "RESOLVED", sorted(set(markers))


def bilateral(paths, sites, start, end):
    chosen, status, positions = decide(paths, sites)
    if chosen is None:
        return chosen, status, positions
    for part in ([s for s in sites if s[0] < start], [s for s in sites if s[0] >= end]):
        if decide(paths, part)[0] != chosen:
            return None, "ONE_SIDED_OR_SPARSE", positions
    return chosen, status, positions
