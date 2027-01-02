"""Autosomal fallback for one unresolved cluster. No pedigree, panel or event size input."""
from collections import Counter, defaultdict
from math import log
from statistics import median

from .trio_tr_reads import distance


def strands(group):
    rev = sum(r.reverse for r in group)
    return [len(group) - rev, rev]


def partition(rows, core):
    """Penalized classification likelihood. Common Laplace scale >=1bp."""
    rr = sorted(rows, key=lambda r: (len(core[r.name]), r.name))
    x = [len(core[r.name]) for r in rr]
    n = len(x)

    def dev(v):
        m = median(v)
        return sum(abs(z - m) for z in v)

    def ll(loss):
        scale = max(1, loss / n)
        return -n * log(2 * scale) - loss / scale

    one = ll(dev(x))
    best = None
    for k in range(4, n - 3):
        gap = x[k] - x[k - 1]
        if gap < 2 or min(k, n - k) < 0.25 * n:
            continue
        a, b = x[:k], x[k:]
        la, lb = dev(a), dev(b)
        sep = median(b) - median(a)
        if sep < max(6, 4 * max(la / k, lb / (n - k))):
            continue
        pair = [rr[:k], rr[k:]]
        if min(min(strands(g)) for g in pair) < 2:
            continue
        mix = k * log(k / n) + (n - k) * log(1 - k / n)
        gain = 2 * (ll(la + lb) + mix - one) - 2 * log(n)
        if gain >= 10 and (best is None or gain > best[0]):
            best = (
                gain,
                pair,
                dict(
                    gain=round(gain, 3),
                    gap=gap,
                    separation=sep,
                    medians=[median(a), median(b)],
                    strands=[strands(g) for g in pair],
                ),
            )
    return best


def markers(bam, c, a, b, rows):
    """Biallelic SNPs with strand support on each allele. Positions are 1-based."""
    used = {r.name for r in rows}
    cols = defaultdict(lambda: defaultdict(set))
    strand = {r.name: r.reverse for r in rows}
    for r in bam.fetch(c, a, b):
        if (
            r.flag & 0xF04
            or r.query_name not in used
            or not 20 <= r.mapping_quality < 255
        ):
            continue
        seq, q = r.query_sequence, r.query_qualities
        if q is None:
            continue
        for i, p in r.get_aligned_pairs(matches_only=True):
            if not (a - 6000 <= p <= a - 200 or b + 200 <= p <= b + 6000):
                continue
            if q[i] >= 20 and seq[i] in "ACGT":
                cols[p][seq[i]].add(r.query_name)
    for p, by in sorted(cols.items()):
        if len(by) != 2:
            continue
        h = [by[z] for z in sorted(by)]
        if min(map(len, h)) < max(4, 0.25 * sum(map(len, h))):
            continue
        if any(len({strand[k] for k in g}) != 2 for g in h):
            continue
        yield p + 1, "".join(sorted(by)), h


def linkage(ms, pair):
    left = {r.name for r in pair[0]}
    out = []
    for p, bases, (x, y) in ms:
        concord = len(x & left) + len(y - left)
        total = len(x) + len(y)
        out.append(
            dict(
                pos=p,
                alleles=bases,
                n=[len(x), len(y)],
                errors=min(concord, total - concord),
                short=bases[int(2 * concord < total)],
            )
        )
    return out


def hom_check(rows, core, seq, bam, c, a, b, d, confirm, allow_snp=True):
    """Parental autosomal HOM only. One physical cluster, two inferred copies."""
    n = len(rows)
    d.update(depth=n, strands=strands(rows), miss_if_minor_25pct=round(0.75**n, 8))
    if 0.75**n > 0.005 or min(strands(rows)) < 5:
        return "insufficient_sampling"
    if not seq or "N" in seq:
        return "ambiguous_sequence"
    exact = [r for r in rows if core[r.name] == seq]
    d.update(exact=len(exact), exact_strands=strands(exact))
    if len(exact) < 0.60 * n or min(strands(exact)) < 3:
        return "weak_consensus"
    errors = [distance(core[r.name], seq) for r in rows]
    d.update(max_edit=max(errors))
    d["max_length_error"] = max(abs(len(core[r.name]) - len(seq)) for r in rows)
    if (
        d["max_length_error"] > 2
        or max(errors) > 5
        or sum(e > 2 for e in errors) > 0.05 * n
    ):
        return "sequence_outlier"
    if any(
        count >= 3 and s != seq
        for s, count in Counter(core[r.name] for r in rows).items()
    ):
        return "recurrent_alternative"
    # Demand complete capture of primary overlap, with generous anchor margins.
    seen = set()
    for r in bam.fetch(c, a, b):
        if r.flag & 0x704:
            continue
        if (
            r.is_supplementary
            or not 30 <= r.mapping_quality < 255
            or r.reference_start > a - 200
            or r.reference_end < b + 200
            or r.query_name in seen
            or r.has_tag("SA")
        ):
            return "dropout_risk"
        seen.add(r.query_name)
    if seen != {r.name for r in rows}:
        return "uncounted_molecules"
    if allow_snp:
        ms = list(markers(bam, c, a, b, rows))
        d["markers"] = len(ms)
        for p, bases, h in ms:
            # Both linked groups must independently support the exact sequence.
            names = {r.name for r in exact}
            if any(len(names & g) < max(2, 0.5 * len(g)) for g in h):
                return "haplotype_conflict"
    d["assembly"] = confirm(seq)
    return "HOM" if len(d["assembly"]) == 2 else "assembly_unconfirmed"


def resolve(rows, gs, core, seq, bam, c, a, b, parent, confirm):
    mode = "full"
    d = {"mode": mode, "decision": "ineligible"}
    if c.removeprefix("chr") not in {str(i) for i in range(1, 23)}:
        return gs, d
    if len(gs) != 1 or not rows or len(gs[0]) != len(rows) or len(core) != len(rows):
        return gs, d
    if any(r.hp in (1, 2) or not core.get(r.name) for r in rows):
        return gs, d
    fit = partition(rows, core)
    if fit:
        _, pair, diag = fit
        d.update(diag)
        link = linkage(list(markers(bam, c, a, b, rows)), pair)
        d["phase"] = link
        if any(t["errors"] for t in link):
            return gs, dict(d, decision="phase_conflict")
        if link:
            return pair, dict(d, decision="HET_linked")
        if diag["gain"] >= 20 and diag["gap"] >= 5:
            return pair, dict(d, decision="HET_length")
        return gs, dict(d, decision="weak_length")
    if not parent:
        return gs, dict(d, decision="no_split")
    d["decision"] = hom_check(rows, core, seq, bam, c, a, b, d, confirm, True)
    return gs, d
