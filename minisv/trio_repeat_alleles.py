"""Local allele competition for review only; no candidate discovery.

Adapted from the project's repeat shadow experiments (v2/v3). The local
anchoring and two-template comparison ideas are shared with merosSV v0.3.0.
"""
import math
import re
from itertools import product

import edlib


def dist(x, y):
    return edlib.align(x, y)["editDistance"]


def molecule_id(name):
    """Collapse only PacBio CCS/subread names, not arbitrary slash-delimited IDs."""
    parts = name.split("/")
    if (
        len(parts) >= 3
        and parts[1].isdigit()
        and (parts[2] == "ccs" or re.fullmatch(r"\d+_\d+", parts[2]))
    ):
        return tuple(parts[:2])
    return name


def shifts(x, y):
    d = len(y) - len(x)
    # Equivalent deletions of d bases range from the first compatible
    # suffix to the last compatible prefix, inclusive.
    left = len(x)
    while left and x[left - 1] == y[left + d - 1]:
        left -= 1
    right = 0
    while right < len(x) and x[right] == y[right]:
        right += 1
    return range(left, right + 1)


def unique(seq, s):
    i = seq.find(s)
    return i if i >= 0 and i == seq.rfind(s) else None


class Competition:
    """Force alignments to respect conserved boundaries outside every equivalent shift."""

    def __init__(self, bg, b, ins):
        self.bg = sorted(set(bg))
        self.b = b
        self.d = d = len(ins)
        self.ins = ins
        self.alt = [s[:b] + ins + s[b:] for s in self.bg]
        off = [i for s, t in zip(self.bg, self.alt) for i in shifts(s, t)]
        self.lo, self.hi = min(off), max(off)
        # Find shared, locally unique exact words outside the shift envelope.
        self.options = []
        for k in (41, 61):
            left = []
            right = []
            for side, indices in (
                (left, range(self.lo - k, -1, -1)),
                (right, range(self.hi, len(self.bg[0]) - k + 1)),
            ):
                for i in indices:
                    w = self.bg[0][i : i + k]
                    if set(w) - set("ACGT"):
                        continue
                    if all(unique(s, w) == i for s in self.bg) and all(
                        unique(t, w) == i + (d if side is right else 0)
                        for t in self.alt
                    ):
                        side.append((i, w))
            self.options.append((k, left, right))

    def score(self, q):
        pairs = []
        for k, L, U in self.options:

            def nearest(bank):
                for j, w in bank:
                    y = unique(q, w)
                    if y is not None:
                        return j, y

            x, y = nearest(L), nearest(U)
            if not x or not y:
                continue
            i, u = x
            j, v = y
            if v < u + k:
                continue
            # Never let matching anchors inflate the allowed error budget.
            core = q[u + k : v]
            bg = [s[i + k : j] for s in self.bg]
            al = [s[i + k : j + self.d] for s in self.alt]
            ref, alt, call = compare(core, bg, al)
            delta = len(core) - len(bg[0])
            pairs.append((k, call, delta, ref, alt, i - self.b, j - self.b))
        if not pairs:
            return "NO_PAIR", []
        calls = {p[1] for p in pairs}
        if len(calls) > 1:
            return "DISAGREE", pairs
        return pairs[0][1], pairs


def compare(seq, refs, alts):
    x, y = [min(dist(seq, m) for m in models) for models in (refs, alts)]
    length = min(map(len, refs))
    label = (
        "UNKNOWN"
        if abs(x - y) < 10 or min(x, y) > 0.08 * length
        else ("REF" if x < y else "ALT")
    )
    return x, y, label


def edits(q, t):
    al = edlib.align(q, t, task="path")
    i = j = 0
    result = {}
    for n, op in re.findall(r"(\d+)([=XID])", al["cigar"]):
        n = int(n)
        if op == "I":
            result["insertion", j] = q[i : i + n]
        if op in "DX":
            for u in range(n):
                result["base", j + u] = q[i + u] if op == "X" else ""
        if op != "D":
            i += n
        if op != "I":
            j += n
    require(i == len(q) and j == len(t), "alignment_incomplete")
    return result


class Hold(Exception):
    """Cannot resolve an existing conflict from the frozen evidence."""


def require(ok, reason):
    if not ok:
        raise Hold(reason)


def joint(model, q, window, refs, alts):
    """Disagreement or an absent window cannot establish a negative call."""
    loc, pairs = model.score(q)
    if any(p[1] == "ALT" for p in pairs):
        return "ALT"
    if not window:
        return "UNKNOWN"
    dr, da, broad = compare(window, refs, alts)
    if broad == "ALT":
        return "ALT"
    require(da - dr >= 10, "wide_unresolved")
    if loc == broad == "REF" and len(pairs) >= 2:
        return "REF"
    return "UNKNOWN"


def ambiguity(obs, ref, cols, refs, alts):
    require(ref in refs and 0 < len(cols) <= 6 and obs, "ambiguous_context")
    cols = list(map(tuple, cols))
    seen = [edits(s, ref) for s in obs]
    require(set().union(*seen) == set(cols), "unmodeled_columns")
    choices = []
    for key in cols:
        default = ref[key[1]] if key[0] == "base" else ""
        choices.append(sorted({d.get(key, default) for d in seen}))
    require(math.prod(map(len, choices)) <= 256, "many_hypotheses")
    rows = []
    for alleles in product(*choices):
        alt = dict(zip(cols, alleles))

        seq = "".join(
            alt.get(("insertion", i), "") + alt.get(("base", i), ref[i : i + 1])
            for i in range(len(ref) + 1)
        )
        dr, da, call = compare(seq, refs, alts)
        rows.append(dict(observed=seq in obs, ref=dr, alt=da, call=call))
    return rows
