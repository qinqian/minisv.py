"""Diploid reconstruction using only observations from one sample and locus."""
from collections import Counter
from statistics import median

from .trio_tr_reads import distance


def consensus_engine():
    try:
        import minisv_poa
    except ImportError as error:
        raise RuntimeError(
            "Install the MiniSV native_tr wheel for native TR input"
        ) from error
    return minisv_poa


def trim(group):
    center = median(r.core_length for r in group)
    mad = median(abs(r.core_length - center) for r in group)
    # Reject two comparably supported, separated length modes on one HP.
    sizes = sorted(r.core_length for r in group)
    for i in range(2, len(sizes) - 1):
        if min(i, len(sizes) - i) * 4 >= len(sizes) and sizes[i] - sizes[i - 1] > max(
            24, 0.045 * center
        ):
            return []
    limit = max(8, min(0.08 * center, 4 * mad))
    return [r for r in group if abs(r.core_length - center) <= limit]


def phase_pair(rows):
    blocks = {}
    for r in rows:
        if r.ps is not None and r.hp in (1, 2):
            blocks.setdefault(r.ps, [[], []])[r.hp - 1].append(r)
    if not blocks:
        return None
    ps = max(
        blocks, key=lambda p: (sum(map(len, blocks[p])), min(map(len, blocks[p])), p)
    )
    pair = blocks[ps]
    if min(map(len, pair)) < 3 or sum(map(len, pair)) < 0.75 * len(rows):
        return None
    clean = list(map(trim, pair))
    if min(map(len, clean)) < 3 or any(
        len(a) < 0.65 * len(b) for a, b in zip(clean, pair)
    ):
        return None
    return clean


def representative(g, core):
    """Use an observed sequence minimizing capped edit loss, never a chimeric consensus."""
    center = median(len(core[r.name]) for r in g)
    counts = Counter(core[r.name] for r in g)
    if len(counts) == 1 or counts.most_common(1)[0][1] > len(g) / 2:
        best = counts.most_common(1)[0][0]
    else:
        order = sorted(counts, key=lambda x: (-counts[x], abs(len(x) - center), x))
        # Cap CPU on giant arrays; uniformly sample the ordered molecules.
        size = 5 if center > 4096 else 13
        seqs = sorted(core[r.name] for r in g)
        panel = (
            seqs
            if len(seqs) <= size
            else [seqs[round(i * (len(seqs) - 1) / (size - 1))] for i in range(size)]
        )
        cap = max(12, round(0.08 * center))

        def loss(x):
            return (
                sum(min(cap, distance(x, y)) for y in panel),
                -counts[x],
                abs(len(x) - center),
                x,
            )

        best = min(order[:size], key=loss)
    return min(r.name for r in g if core[r.name] == best)


def consensus(g, core, seed):
    """Bounded global POA with independent input orders, scored against all members."""

    if len(g) < 3 or not seed or len(seed) > 4096:
        return seed
    reads = [core[r.name] for r in g]
    if any(not x or len(x) > 4096 for x in reads) or reads.count(seed) * 2 > len(reads):
        return seed
    center = median(map(len, reads))
    panel = sorted(reads, key=lambda x: (abs(len(x) - center), x))[:11]
    opts = {seed}
    for seqs in (panel, panel[::-1], sorted(panel, key=len)):
        x = consensus_engine().poa(seqs, algorithm=1, genmsa=False)[0]
        if (
            x
            and abs(len(x) - center) <= max(8, 0.03 * center)
            and not set(x) - set("ACGT")
        ):
            opts.add(x)

    def score(x):
        d = [distance(x, y) for y in reads]
        return sum(d), max(d), x != seed, abs(len(x) - center), x

    return min(opts, key=score)


def anchored_core(seq, left, right, i, j):
    """Realign displaced TR boundaries against flanks, independent of trio status."""
    import edlib

    if not (0 < i < j < len(seq)) or len(left) != 200 or len(right) != 200:
        return seq[i:j]

    def shift(ref, read, n):
        if abs(n - len(ref)) < 8 or set(ref) - set("ACGT"):
            return n
        fit = edlib.align(ref, read[:300], mode="SHW", task="locations")
        choices = [b + 1 for a, b in fit["locations"]]
        if not choices or fit["editDistance"] > 40 or max(choices) - min(choices) > 4:
            return n
        best = min(choices, key=lambda x: abs(x - n))
        if abs(best - n) > 64 or distance(ref, read[:n]) - fit["editDistance"] < 5:
            return n
        return best

    a = shift(left, seq, i)
    b = len(seq) - shift(right[::-1], seq[::-1], len(seq) - j)
    return seq[a:b] if b > a else seq[i:j]


def bimodal(rows):
    """Only model two separated modes. Reject low coverage, comparable third modes and gross outliers."""
    n = len(rows)
    if not 6 <= n <= 100:
        return None
    ordered = sorted(rows, key=lambda r: (r.core_length, r.name))
    lengths = [r.core_length for r in ordered]
    if not 0 < lengths[0] or lengths[-1] > 4096:
        return None
    fits = []
    for i in range(3, n - 2):
        a, b = lengths[:i], lengths[i:]
        gap = b[0] - a[-1]
        lo, hi = median(a), median(b)
        if gap < max(15, 0.025 * hi) or hi - lo < max(30, 0.07 * hi):
            continue
        if any(
            max(abs(x - m) for x in t) > max(10, 0.105 * m)
            for t, m in [(a, lo), (b, hi)]
        ):
            continue
        dev = sum(abs(x - m) for t, m in [(a, lo), (b, hi)] for x in t)
        fits.append((dev, i))
    if not fits:
        return None
    fits.sort()
    stable = [i for d, i in fits if d <= 1.15 * fits[0][0]]
    low, high = min(stable), max(stable)
    # Do not assign a molecule to either haplotype if comparably good splits disagree.
    if high - low > max(1, n // 10):
        return None
    dev, i = fits[0]
    if dev > 0.5 * sum(abs(x - median(lengths)) for x in lengths):
        return None
    pair = [ordered[:low], ordered[high:]]
    # Support separation in sequence space, beyond the length-only model.
    centers = []
    for group in pair:
        parts = [r.seq for r in group]
        centers.append(
            min(parts, key=lambda x: (sum(distance(x, y) for y in parts), x))
        )
    for j, g in enumerate(pair):
        if sum(
            distance(t.seq, centers[j]) + 10 < distance(t.seq, centers[1 - j])
            for t in g
        ) < 0.75 * len(g):
            return None
    return pair


def strand_consensus(group, core, seed):
    """Select an orientation-balanced sequence from observed and POA candidates only."""
    if not 4 <= len(group) <= 16 or not 50 <= len(seed) <= 4096:
        return seed

    strands = [
        sorted(core[r.name] for r in group if r.reverse == rev) for rev in (False, True)
    ]
    if min(map(len, strands)) < 2:
        return seed
    reads = strands[0] + strands[1]
    if (
        not all(reads)
        or max(map(len, reads)) > 4096
        or reads.count(seed) > len(group) / 2
    ):
        return seed
    m = median(map(len, reads))
    if abs(median(map(len, strands[0])) - median(map(len, strands[1]))) < max(
        5, 0.025 * m
    ):
        return seed

    def order(xs):
        return sorted(xs, key=lambda x: (abs(len(x) - m), x))

    a, b = map(order, strands)
    candidates = {seed, *reads}
    for panel in (a + b, b + a, a[::-1] + b[::-1], b[::-1] + a[::-1]):
        for flip in (False, True):
            seqs = [x[::-1] for x in panel] if flip else panel
            x = consensus_engine().poa(seqs, algorithm=1, genmsa=False)[0]
            if flip:
                x = x[::-1]
            if x and not set(x) - set("ACGT") and abs(len(x) - m) <= max(6, 0.04 * m):
                candidates.add(x)

    def cost(x):
        ds = [[distance(x, y) for y in g] for g in strands]
        mse = sum(sum(d * d for d in side) / len(side) for side in ds)
        return mse, sum(map(sum, ds)), x != seed, x

    best = min(candidates, key=cost)
    if cost(best)[1] > 1.15 * cost(seed)[1]:
        return seed
    return best


def feature(seq):
    u = (seq.count("A") + seq.count("G")) / max(1, len(seq))
    return "R" if u >= 0.80 else "Y" if u <= 0.20 else "N"


def fit_group(g, core, seed):
    if not 3 <= len(g) <= 60 or not 60 <= len(seed) <= 4096:
        return seed
    if feature(seed) != "R":
        return seed
    model = {"offset": -0.001674964037129844, "weight": 0.5169215560788889}

    seqs = [core[r.name] for r in g]
    if not all(seqs) or max(map(len, seqs)) > 4096 or seqs.count(seed) > len(g) / 2:
        return seed
    m = median(map(len, seqs))
    if max(map(len, seqs)) - min(map(len, seqs)) < max(4, 0.008 * m):
        return seed

    # Inverse within-strand disagreement per molecule. A singleton never has a full strand vote.
    def w(r):
        return 1 - model["weight"] if r.reverse else model["weight"]

    def length(r):
        return len(core[r.name]) / (1 + (-0.5 if r.reverse else 0.5) * model["offset"])

    panel = sorted(g, key=lambda r: (abs(length(r) - m), core[r.name], r.name))[:11]
    reads = [core[r.name] for r in panel]
    opts = {seed, *reads}
    for order in (reads, reads[::-1], sorted(reads, key=len)):
        for flip in (True, False):
            x = consensus_engine().poa(
                [q[::-1] for q in order] if flip else order, algorithm=1, genmsa=False
            )[0]
            if flip:
                x = x[::-1]
            if x and not set(x) - set("ACGT") and abs(len(x) - m) <= max(8, 0.03 * m):
                opts.add(x)

    def loss(x):
        # Weighted absolute sequence loss, with a smaller bias-corrected length term.
        def cost(r):
            d = distance(x, core[r.name])
            e = abs(len(x) - length(r))
            return w(r) * (d + 0.3 * e)

        return sum(cost(r) for r in g), x != seed, x

    best = min(opts, key=loss)
    return best if loss(best)[0] < 0.99 * loss(seed)[0] else seed
