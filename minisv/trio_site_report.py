"""Group high-confidence INS/DEL records from one family run for display."""
import argparse
import collections
import hashlib
import itertools
import json
from pathlib import Path

import edlib

from .trio_c3_only import indexed_fasta
from .trio_parent_placement import FLANK
from .trio_repeat_alleles import molecule_id

HC = "HIGH_CONFIDENCE_CANDIDATE"
VERSION = "1.0"


def _high_confidence(x):
    return x["tier"] == HC


def _local(x):
    return x["basis"] == "PARENT_ALLELE"


def _branch(x):
    return "P" if _local(x) else "R"


def _molecules(x):
    z = x["flank_recheck"]["C"]
    names = z["specific_names"]
    if not isinstance(names, list) or not all(
        isinstance(n, str) and n.strip() and n != "*" for n in names
    ):
        return set()
    return {molecule_id(n) for n in names}


def _allele(x):
    if _local(x):
        return x["child_sequence"].upper()
    if x["type"] != "INS":
        raise ValueError("expected insertion")
    seq = x["child_sequence"].upper()
    if len(seq) != 2 * FLANK + x["delta"]:
        raise ValueError("invalid child sequence")
    return seq[FLANK:-FLANK]


def _padded_allele(x, y, ref):
    if x["chrom"] != y["chrom"]:
        raise ValueError("different chromosomes")
    a = min(x["start"], y["start"])
    b = max(x["end"], y["end"])
    left = ref.fetch(x["chrom"], a, x["start"])
    right = ref.fetch(x["chrom"], x["end"], b)
    if len(left) != x["start"] - a or len(right) != b - x["end"]:
        raise ValueError("incomplete reference interval")
    return left.upper() + _allele(x) + right.upper()


def _site_key(x):
    size = abs(x["delta"])
    return (
        x["family_id"],
        x["sample"],
        x["chrom"],
        x["type"],
        x["start"],
        "sv" if 50 <= size <= 50000 else "short" if 30 <= size < 50 else "outside",
    )


def _order(x):
    return x["basis"], abs(x["delta"]), x["event_id"]


def _joinable(x, y, ref):
    # Both inputs already share the same child, anchor, direction and tier.
    if "outside" in (_site_key(x)[-1], _site_key(y)[-1]):
        return False
    if any(
        z.get("audit_flags")
        or not isinstance(z.get("child_sequence"), str)
        or not z["child_sequence"]
        or not set(z["child_sequence"].upper()) <= set("ACGT")
        for z in (x, y)
    ):
        return False
    if _site_key(x)[-1] != _site_key(y)[-1] and not (_local(x) and _local(y)):
        return False
    # When only one branch is local, put it first for the flank checks.
    if not _local(x) and _local(y):
        x, y = y, x
    if not _local(y) and y["type"] != "INS":
        return False
    try:
        a, b = _molecules(x), _molecules(y)
        if len(a & b) < 3:
            return False
        if _local(y):
            return (
                a == b
                and x.get("trid")
                and x.get("child_model")
                and x["trid"] == y["trid"]
                and x["end"] == y["end"]
                and x["child_model"] == y["child_model"]
                and _allele(x) == _allele(y)
            )
        if _local(x):
            if 2 * len(a & b) <= min(len(a), len(b)):
                return False
        elif a != b:
            return False
        for z in [x, y]:
            if _local(z):
                continue
            if (
                z["end"] != z["start"]
                or len(z["child_sequence"]) != 2 * FLANK + z["delta"]
            ):
                return False
            pos = z["start"]
            s = z["child_sequence"].upper()
            if (
                pos < FLANK
                or ref.fetch(z["chrom"], pos - FLANK, pos).upper() != s[:FLANK]
                or ref.fetch(z["chrom"], pos, pos + FLANK).upper() != s[-FLANK:]
            ):
                return False
        u, v = _padded_allele(x, y, ref), _padded_allele(y, x, ref)
        # Bound differences using the size of the inserted allele, not the TR span.
        return (
            set(u + v) <= set("ACGT")
            and edlib.align(u, v, k=int(0.08 * min(abs(x["delta"]), abs(y["delta"]))))[
                "editDistance"
            ]
            >= 0
        )
    except (KeyError, TypeError, ValueError):
        return False


def _groups(items, ref):
    """Keep all members separate when pairwise links do not form a clique."""
    bins = collections.defaultdict(list)
    seen = set()
    for x in items:
        if x["type"] not in ("INS", "DEL"):
            continue
        if not all(
            isinstance(x.get(k), str) and x[k].strip()
            for k in ("event_id", "sample", "family_id", "chrom")
        ):
            raise ValueError("invalid identity")
        if (
            any(
                not isinstance(x.get(k), int) or isinstance(x[k], bool)
                for k in ("start", "end", "delta")
            )
            or not 0 <= x["start"] <= x["end"]
            or x["delta"] == 0
            or (x["type"] == "INS") != (x["delta"] > 0)
        ):
            raise ValueError("invalid geometry")
        if x.get("basis") not in {"REFERENCE", "PARENT_ALLELE"}:
            raise ValueError("invalid INS/DEL basis")
        if x["event_id"] in seen:
            raise ValueError("duplicate event id")
        seen.add(x["event_id"])
        if _high_confidence(x):
            bins[_site_key(x)[:-1]].append(x)
    for _, bucket in sorted(bins.items()):
        bucket.sort(key=_order)
        links = {i: {i} for i in range(len(bucket))}
        for i, j in itertools.combinations(links, 2):
            if _joinable(bucket[i], bucket[j], ref):
                links[i].add(j)
                links[j].add(i)
        seen = set()
        for i in links:
            if i in seen:
                continue
            neighbors = links[i]
            if all(links[j] == neighbors for j in neighbors):
                seen.update(neighbors)
                yield [bucket[j] for j in sorted(neighbors)], False
            else:
                seen.add(i)
                yield [bucket[i]], True


def _describe(dataset, members, blocked, ref):
    x = members[0]
    diffs = [
        edlib.align(_padded_allele(u, v, ref), _padded_allele(v, u, ref))[
            "editDistance"
        ]
        for u, v in itertools.combinations(members, 2)
    ]
    if blocked:
        status = "AMBIGUOUS_LINK"
    elif len(members) == 1:
        status = "SINGLE"
    elif max(diffs):
        status = "SEQUENCE_ALTERNATIVES"
    else:
        status = "SAME_CHILD_SEQUENCE"
    parent_models = sorted(
        {m for t in members if _local(t) for m in t.get("parent_sequences", {})}
    )
    origins = sorted({m[0] for m in parent_models})
    # Reverse assignment keeps the first record in the stable group order.
    by_band = {_site_key(t)[-1]: t["event_id"] for t in reversed(members)}
    identity = json.dumps(
        [VERSION, dataset, x["family_id"], [t["event_id"] for t in members]],
        ensure_ascii=True,
    )
    return dict(
        schema=VERSION,
        site_id=hashlib.sha256(identity.encode()).hexdigest(),
        family_id=x["family_id"],
        parent_models=parent_models,
        origins=origins,
        origin_ambiguous=len(origins) > 1
        or any(t.get("origin_ambiguous") for t in members),
        length_ambiguous=len({t["delta"] for t in members if _local(t)}) > 1,
        representative_by_band=by_band,
        dataset=dataset,
        sample=x["sample"],
        chrom=x["chrom"],
        anchor=x["start"],
        type=x["type"],
        band="CROSS_BAND" if len(by_band) > 1 else _site_key(x)[-1],
        status=status,
        n=len(members),
        branches="".join(map(_branch, members)),
        max_edit=max(diffs, default=0),
        event_ids="|".join(z["event_id"] for z in members),
        signed_deltas="|".join(str(z["delta"]) for z in members),
        parent_deltas="|".join(
            map(str, sorted({z["delta"] for z in members if _local(z)}))
        ),
    )


def report(items, ref, dataset):
    """Build a view. Every accepted record is embedded once, in full."""
    if not dataset.strip():
        raise ValueError("empty dataset")
    for members, block in _groups(items, ref):
        yield dict(**_describe(dataset, members, block, ref), source_records=members)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reviewed", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--dataset", required=True)
    args = parser.parse_args()
    with args.reviewed.open(encoding="utf-8") as stream, indexed_fasta(
        args.reference
    ) as ref:
        data = list(report(map(json.loads, stream), ref, args.dataset))
    with args.output.open("x", encoding="utf-8") as out:
        for record in data:
            print(json.dumps(record, sort_keys=True), file=out)


if __name__ == "__main__":
    main()
