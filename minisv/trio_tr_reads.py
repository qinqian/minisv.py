"""Frozen reads-only projection and clustering shared by native TR paths."""
from collections import Counter
from dataclasses import dataclass

import edlib

from .trio_phase_tags import phase_pair
from .trio_repeat_alleles import molecule_id

MINIMUM = 30
MIN_SUPPORT = 2


@dataclass(frozen=True)
class Observation:
    name: str
    seq: str
    left: str
    right: str
    reverse: bool
    core_length: int
    hp: int | None = None
    ps: int | None = None


def distance(a, b):
    if not a or not b:
        return max(len(a), len(b))
    return edlib.align(a, b, mode="NW", task="distance")["editDistance"]


def usable_alignment(read, start, end):
    """Only terminal soft clips can be projected without changing the TR length."""
    if (
        read.flag & 0xF04
        or not 20 <= read.mapping_quality < 255
        or not read.query_name
        or read.query_name == "*"
        or not read.query_length
        or read.reference_start > start - 100
    ):
        return False
    cigar = read.cigartuples
    return (
        bool(cigar)
        and read.reference_end >= end + 100
        and all(
            n > 0
            and (op in (0, 1, 2, 6, 7, 8) or (op == 4 and i in (0, len(cigar) - 1)))
            for i, (op, n) in enumerate(cigar)
        )
    )


def project(read, start, end):
    """Include boundary insertions; BAM SEQ already follows reference orientation."""
    x, q = read.reference_start, 0
    lo = hi = None
    for op, n in read.cigartuples:
        if op in (0, 7, 8, 2):
            if x <= start <= x + n and lo is None:
                lo = q + (start - x if op != 2 else 0)
            if x <= end <= x + n:
                hi = q + (end - x if op != 2 else 0)
            x += n
            if op != 2:
                q += n
        elif op == 1:
            if x == start and lo is None:
                lo = q
            q += n
            if x == end:
                hi = q
        elif op == 4:
            q += n
        elif op != 6:
            raise ValueError("Unexpected CIGAR")
        if x > end:
            break
    if lo is None or hi is None or hi < lo:
        raise ValueError("Invalid projection")
    return lo, hi


def modes(values):
    """Fast nomination only: tolerant length neighborhoods, not genotype calls."""
    return [
        x
        for x, n in values.items()
        if n >= MIN_SUPPORT
        or sum(values.get(x + i, 0) for i in (-2, -1, 1, 2)) >= MIN_SUPPORT - n
    ]


def seeds(f, m, c, minimum=MINIMUM):
    if not c or not (f or m):
        return []
    if max(max(c) - min(z) for z in (f, m) if z) < minimum - 4 and (
        max(max(z) - min(c) for z in (f, m) if z) < minimum - 4
    ):
        return []
    parents = modes(f) + modes(m)
    return [
        x
        for x in modes(c)
        if parents
        and min(abs(x - y) for y in parents) > 6
        and max(abs(x - y) for y in parents) >= minimum - 4
    ]


def markers(group, k=21):
    cnt = Counter()
    for r in group:
        cnt.update(
            {
                (side, seq[i : i + k])
                for side, seq in enumerate((r.left, r.right))
                for i in range(len(seq) - k + 1)
                if "N" not in seq[i : i + k]
            }
        )
    return {key for key, n in cnt.items() if n >= 2 and 3 * n >= 2 * len(group)}


def observations(bam, ref, c, a, b):
    # If the immediate side carries another indel, try farther anchors
    # independently. Keep exactly the same core coordinates for every molecule.
    if a < 100 or b + 100 > ref.get_reference_length(c):
        return []
    left = ref.fetch(c, max(0, a - 240), a - 32).upper()
    right = ref.fetch(c, b + 32, b + 240).upper()
    found, seen, duplicate = {}, set(), set()
    for r in bam.fetch(c, a, b):
        if r.flag & 0xF04 or not r.query_name or r.query_name == "*":
            continue
        # Count primary aliases before filtering, independent of BAM order.
        key = molecule_id(r.query_name)
        if key in seen:
            duplicate.add(key)
            continue
        seen.add(key)
        if not usable_alignment(r, a, b):
            continue
        s = r.query_sequence
        u, v = project(r, a - 100, b + 100)
        lo, hi = project(r, a - 32, b + 32)
        i, j = project(r, a, b)
        if lo == hi or "N" in s[lo:hi]:
            continue
        lseq, rseq = s[u:lo], s[hi:v]
        lbad = distance(lseq, left[-68:]) > 10
        rbad = distance(rseq, right[:68]) > 10
        wide_left, wide_right = lseq, rseq
        if r.reference_start <= a - 240:
            x, y = project(r, a - 240, a - 172)
            if lbad and distance(s[x:y], left[:68]) > 10:
                continue
            wide_left = s[x:lo]
        elif lbad:
            continue
        if r.reference_end >= b + 240:
            x, y = project(r, b + 172, b + 240)
            if rbad and distance(s[x:y], right[-68:]) > 10:
                continue
            wide_right = s[hi:y]
        elif rbad:
            continue
        # Do not let a duplicate or malformed tag supply a haplotype.
        tags = phase_pair(r)
        if tags is not None:
            hp, ps = tags
        else:
            # An isolated HP still blocks the unphased fallback, but cannot
            # define a phase set. Never use bulk tag values for unsigned PS.
            if (r.has_tag("HP") or r.has_tag("PS")) and sum(
                k in ("HP", "PS") for k, _ in r.get_tags()
            ) > 1:
                raise ValueError("Ambiguous phase tags in primary alignment")
            hp = r.get_tag("HP") if r.has_tag("HP") else None
            ps = None
        obs = Observation(
            r.query_name,
            s[lo:hi],
            wide_left,
            wide_right,
            r.is_reverse,
            j - i,
            hp,
            ps,
        )
        found[key] = obs
    return [found[k] for k in found if k not in duplicate]
