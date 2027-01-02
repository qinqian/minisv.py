"""Supplementary candidate evidence, not a de novo confidence gate."""
from collections import Counter
from statistics import median

import edlib

from .trio_repeat_alleles import molecule_id
from .trio_tr_adaptive import length_groups, models
from .trio_tr_reads import distance


def closest(seq, pool):
    best = len(seq) + max(map(len, pool))
    for other in sorted(pool, key=lambda s: abs(len(s) - len(seq))):
        if abs(len(other) - len(seq)) >= best:
            break
        d = edlib.align(seq, other, k=best - 1)["editDistance"]
        if d >= 0:
            best = d
    return best


def neighbors(family, shifts, reference_length):
    """Require mutual child evidence, even against singleton parental reads."""
    clean = {}
    for k, reads in family.items():
        counts = Counter(molecule_id(x.name) for x in reads)
        clean[k] = [x for x in reads if counts[molecule_id(x.name)] == 1]
    if any(len(clean[k]) < 2 for k in "FM"):
        return []
    parental = [x.seq for r in "FM" for x in clean[r]]
    parents = {r: models(clean[r]) for r in "FM"}
    if not all(parents.values()):
        return []
    results = []
    for block in length_groups(clean["C"]):
        size = median([len(x.seq) for x in block])
        if not any(
            abs(size - reference_length - y) <= max(10, 0.035 * size) for y in shifts
        ):
            continue
        # This arm is for dispersed clusters, not a shortcut around an existing
        # inherited model. Each molecule must beat its closest parental read.
        if len(block) > 40 or size > 10000:
            continue
        support = []
        for x in block:
            d = min(distance(x.seq, y.seq) for y in block if y is not x)
            if d > max(5, len(x.seq) * 0.10):
                break
            parent_dist = closest(x.seq, parental)
            if parent_dist - d < 10 or d > 0.8 * parent_dist:
                break
            support.append((d, parent_dist))
        if len(support) != len(block):
            continue
        remaining = [x for x in clean["C"] if x not in block]
        partners = models(remaining)
        if not partners:
            continue
        options = []
        for role, other in [("F", "M"), ("M", "F")]:
            companion = min(
                (distance(z.seq, w.seq), z.size)
                for z in partners
                for w in parents[other]
            )
            if companion[0] > max(6, 0.05 * companion[1]):
                continue
            for p in parents[role]:
                ds = [len(x.seq) - p.size for x in block]
                ds_med = round(median(ds))
                score = median([distance(x.seq, p.seq) for x in block]) + companion[0]
                options.append((score, ds_med, role, p.size, min(ds), max(ds)))
        if not options or len({x[1] > 0 for x in options}) > 1:
            continue
        options.sort()
        # Never select a distant SV because the closer model is below threshold.
        if not 30 <= abs(options[0][1]) <= 50000 or any(
            x[4] * x[5] <= 0 for x in options
        ):
            continue
        results.append(
            dict(
                ranked_delta=options[0][1],
                depth=len(block),
                options=options,
                support=support,
                names=sorted(x.name for x in block),
                audit=["DISPERSED_CANDIDATE_ONLY"],
            )
        )
    return results
