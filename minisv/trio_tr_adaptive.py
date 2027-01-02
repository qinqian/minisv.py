"""Native HiFi trio length candidates. No reference-panel or TRGT imports."""
from collections import Counter
from dataclasses import dataclass
from statistics import median

import edlib

from .trio_repeat_alleles import molecule_id
from .trio_tr_reads import distance, markers


@dataclass
class Allele:
    seq: str
    reads: list
    kmers: set
    spread: float
    method: str

    @property
    def size(self):
        return len(self.seq)


def length_groups(rows):
    """Split at valleys. MAD trims tails only after separating modes."""
    groups = []
    for read in sorted(rows, key=lambda r: (len(r.seq), r.seq, r.name)):
        n = len(read.seq)
        tolerance = min(32, max(10, round(0.035 * n)))
        if (
            not groups
            or n - len(groups[-1][-1].seq) > tolerance
            or n - len(groups[-1][0].seq) > max(48, 3 * tolerance)
        ):
            groups.append([])
        groups[-1].append(read)
    for g in groups:
        center = median([len(r.seq) for r in g])
        mad = median([abs(len(r.seq) - center) for r in g])
        retained = [r for r in g if abs(len(r.seq) - center) <= max(8, 4 * mad)]
        if len(retained) >= 2:
            yield retained


def sequence_groups(group):
    # Complete assignment to an observed center, avoiding single-link chains.
    # Low-complexity length noise should not split a well-separated mode.
    n = median([len(r.seq) for r in group])
    buckets = []
    for r in sorted(group, key=lambda r: (abs(len(r.seq) - n), r.seq, r.name)):
        best = None
        for j, g in enumerate(buckets):
            template = g[0].seq
            limit = max(4, min(120, round(0.035 * n))) + abs(len(template) - len(r.seq))
            d = edlib.align(r.seq, template, k=limit)["editDistance"]
            if d >= 0 and (best is None or d < best[0]):
                best = (d, j)
        if best is None:
            buckets.append([r])
        else:
            buckets[best[1]].append(r)
    return [b for b in buckets if len(b) >= 2]


def template(reads):
    """Frozen discovery uses the observed center before consensus genotyping."""
    center = median([len(r.seq) for r in reads])
    spread = median([abs(len(r.seq) - center) for r in reads])
    ordered = sorted(reads, key=lambda r: (abs(len(r.seq) - center), r.name))
    seq = ordered[0].seq
    method = "observed"
    return Allele(seq, reads, markers(reads), spread, method)


def models(rows):
    ids = Counter(molecule_id(r.name) for r in rows)
    unique = [r for r in rows if ids[molecule_id(r.name)] == 1]
    return [
        template(g) for part in length_groups(unique) for g in sequence_groups(part)
    ]


def marker_units(target, source, others):
    # Each SNP can create 21 correlated 21-mers. Bound the influence of this
    # evidence; absent markers are not negative evidence.
    private = source.kmers.difference(*(a.kmers for a in others))
    return len(private & target.kmers)


def best_unchanged(second, opposite):
    # Do not allow an unexplained opposite allele to count as an exact match.
    if not second or not opposite:
        return None
    return min((distance(b.seq, p.seq), b.size) for b in second for p in opposite)


def rank(family, minimum=30):
    """Compare feasible transmissions, retaining signed alternatives for audit."""
    output = []
    parents = [(role + str(j), a) for role in "FM" for j, a in enumerate(family[role])]
    if not parents:
        return []
    for i, t in enumerate(family["C"]):
        second = [a for a in family["C"] if a is not t]
        hypotheses = []
        inherited = False
        for k, p in parents:
            delta = t.size - p.size
            edit = distance(t.seq, p.seq)
            # Near-identical supported parental models veto a new allele.
            if edit <= max(3, round(0.012 * t.size)) and abs(delta) < minimum:
                inherited = True
                break
            opp = "M" if k.startswith("F") else "F"
            other = best_unchanged(second, family[opp])
            usable = other is None or other[0] <= max(5, round(0.04 * other[1]))
            shared = marker_units(t, p, [x for _, x in parents if x is not p])
            cost = edit + (other[0] if other else 0)
            hypotheses.append(
                dict(
                    parent=k,
                    delta=delta,
                    edit=edit,
                    other=other,
                    shared=shared,
                    score=cost,
                    usable=usable,
                    size=p.size,
                    depth=len(p.reads),
                    method=p.method,
                )
            )
        if inherited:
            continue
        viable = [h for h in hypotheses if h["usable"]]
        ordered = sorted(viable or hypotheses, key=lambda h: (h["score"], h["parent"]))
        best = ordered[0]
        if not minimum <= abs(best["delta"]) <= 50000:
            continue
        reasons = []
        if not viable:
            reasons.append("UNEXPLAINED_PARTNER")
        if best["other"] is None:
            reasons.append("NO_PARTNER_MODEL")
        if len({h["delta"] for h in ordered}) > 1:
            reasons.append("AMBIGUOUS_DELTA")
        if any(len(family[r]) != 2 for r in "FMC"):
            reasons.append("COPY_COUNT_UNRESOLVED")
        output.append(
            dict(
                group=i,
                ranked_delta=best["delta"],
                deltas=sorted({h["delta"] for h in ordered}),
                size=t.size,
                depth=len(t.reads),
                spread=t.spread,
                method=t.method,
                audit=reasons,
                hypotheses=hypotheses,
                names=sorted(r.name for r in t.reads),
            )
        )
    return output
