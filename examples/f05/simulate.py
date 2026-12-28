"""Deterministic indexed BAM challenges for downstream F04 and F05 review.
F03 candidates are supplied directly; no de novo discovery is simulated.
"""
import argparse
import csv
import random
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pysam

from minisv.trio_repeat_review import review_f05

CH = "chr2"
A = 800
N = 1600


def fasta(path, contig, seq):
    path.write_text(">" + contig + "\n" + seq + "\n")
    pysam.faidx(str(path))
    return str(path)


def change(seq, i):
    return seq[:i] + {"A": "C", "C": "G", "G": "T", "T": "A"}[seq[i]] + seq[i + 1 :]


def setup(root, index, seed):
    rng = random.Random(index + seed)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    d = 30 + index % 20
    motif = dna(d)
    copies = 2 + (index // 4 + index) % 2
    s = dna(A) + motif * copies + dna(N - A - copies * d)
    other = change(s, A - 163)
    ref = fasta(root / "ref.fa", CH, s)
    specs = {}
    for k in ("F0", "F1", "M0", "M1"):
        alt = k[-1] == "1"
        template = other if alt else s
        ctg = "h" + k
        fa = fasta(root / (k + ".fa"), ctg, template)
        paf = root / (k + ".paf")
        p = A - 163
        cs = f":{p}*{s[p].lower()}{other[p].lower()}:{N-p-1}" if alt else f":{N}"
        fields = [
            ctg,
            N,
            0,
            N,
            "+",
            CH,
            N,
            0,
            N,
            N - int(alt),
            N,
            60,
            "tp:A:P",
            "cs:Z:" + cs,
        ]
        paf.write_text("\t".join(map(str, fields)) + "\n")
        specs[k] = dict(fasta=fa, paf=str(paf))
    return s, other, ref, specs, motif, dna(d - 5)


def bam(path, role, s, other, ins, neighbor, case, source, rev):
    hd = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CH, "LN": N}],
        "RG": [{"ID": role, "SM": role}],
    }
    records = []
    expected = []
    for hp in (1, 2):
        for j in range(10):
            name = f"{role}/{100*hp+j}/ccs"
            template = s if hp == 1 else other
            special = role == source and hp == 2 and j == rev
            full_alt = (role == "C" and hp == 2) or (
                role == source and hp == 2 and case == "inherited"
            )
            if role == "C" and hp == 2:
                expected.append(name)
            start, end = A - 450, A + 450
            gaps = []
            if case in EXTRA:
                if role == source and hp == 2:
                    if case == "one_reverse" and j % 2 and j > 1:
                        continue
                    if case == "low_ratio" and j < 3:
                        # Keep marker and flanks, introduce discordance at the distal end.
                        gaps.append((A + 145, len(ins) + 4))
                    if case == "strand_snv":
                        if j >= 8:
                            continue
                        if j == rev:
                            template = change(template, A + 30)
                    if case == "partial_pair" and j < 3:
                        end = A + 200
                        start = A - 200
                        for k in range(130, 200, 12):
                            template = change(template, A + k)
                    if case == "realistic_REF":
                        for k in ((j * 37) % 300 - 140, (j * 71) % 290 - 130):
                            template = change(template, A + k)
                if special:
                    if case == "near_gap":
                        gaps.append((A - 38, neighbor))
                    if case in (
                        "far_ALT",
                        "near_gap",
                        "shift_gap",
                        "carrier_noisy",
                        "alt_deletion",
                        "single_noise",
                    ):
                        unit = ins
                        if case in ("single_noise", "carrier_noisy"):
                            for k in range(1, len(ins), 5):
                                unit = change(unit, k)
                        if case == "carrier_noisy":
                            start = A - 50
                            end = A + 130
                        if case == "far_ALT":
                            gaps.append((A - 260, neighbor))
                        gaps.append((A + len(ins) if case == "shift_gap" else A, unit))
                    if case in ("shift_gap", "alt_deletion", "deletion_REF"):
                        gaps.append((A + 115, len(ins)))
                if full_alt:
                    gaps.append((A, ins))
            else:
                if special and case in (
                    "short_ALT",
                    "short_REF",
                    "short_shifted",
                    "short_noisy",
                ):
                    start = A - 50
                    end = A + 125
                if special and case in (
                    "single",
                    "near_ALT",
                    "upstream_ALT",
                    "short_ALT",
                    "short_noisy",
                    "balanced_gaps",
                    "noise_ALT",
                    "shifted",
                    "short_shifted",
                    "canceled",
                    "masked_ALT",
                ):
                    full_alt = True
                if special and case in ("near_ALT", "near_REF"):
                    gaps.append((A - 40, neighbor))
                if special and case in ("upstream_ALT", "upstream_REF"):
                    gaps.append((A - 275, neighbor))
                if special and case == "canceled":
                    # Minus and plus one identical copy; observed sequence and alignment
                    # are identical to REF. This is an identifiability check, not inheritance.
                    full_alt = False
                    assert template[A : A + len(ins)] == ins
                    template = template[:A] + ins + template[A + len(ins) :]
                if full_alt:
                    offset = (
                        len(ins)
                        if special and case in ("shifted", "short_shifted")
                        else 0
                    )
                    unit = ins
                    if special and case in ("noise_ALT", "short_noisy"):
                        for k in range(0, len(ins), 4):
                            unit = change(unit, k)
                    if special and case == "masked_ALT":
                        for k in range(0, len(ins), 2):
                            unit = change(unit, k)
                        template = change(template, A - 2)
                    gaps.append((A + offset, unit))
                if special and case == "balanced_gaps":
                    gaps.append((A + 110, len(ins)))
                if special and case == "noisy_REF":
                    for k in (2, 14, 65):
                        template = change(template, A + k)
                if special and case == "contraction":
                    gaps.append((A, len(ins)))
                if role == source and hp == 2 and case == "low_depth" and j >= 4:
                    continue
                if role == source and case == "one_hp" and hp == 2:
                    continue
                if role == source and case == "strand" and hp == 2 and j % 2:
                    continue
            cigar = []
            seq = ""
            cur = start
            for loc, unit in gaps:
                if loc > cur:
                    seq += template[cur:loc]
                    cigar.append((0, loc - cur))
                if isinstance(unit, str):
                    seq += unit
                    cigar.append((1, len(unit)))
                    cur = loc
                else:
                    cigar.append((2, unit))
                    cur = loc + unit
            seq += template[cur:end]
            cigar.append((0, end - cur))
            read = pysam.AlignedSegment()
            read.query_name = name
            read.flag = 16 * (j % 2)
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = cigar
            read.query_sequence = seq
            read.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            read.set_tag("RG", role)
            if not (role == source and case == "unphased"):
                read.set_tag("HP", hp)
                read.set_tag(
                    "PS", 7 if not (role == source and case == "split_ps") else hp
                )
            records.append(read)
    with pysam.AlignmentFile(str(path), "wb", header=hd) as fh:
        for t in sorted(records, key=lambda t: t.reference_start):
            fh.write(t)
    pysam.index(str(path))
    return expected


CASES = [
    "clean",
    "upstream_REF",
    "near_REF",
    "noisy_REF",
    "short_REF",
    "contraction",
    "low_depth",
    "one_hp",
    "strand",
    "split_ps",
    "unphased",
    "inherited",
    "single",
    "shifted",
    "near_ALT",
    "upstream_ALT",
    "noise_ALT",
    "short_ALT",
    "short_noisy",
    "short_shifted",
    "balanced_gaps",
    "masked_ALT",
    "canceled",
]


EXTRA = [
    "realistic_REF",
    "far_ALT",
    "one_reverse",
    "low_ratio",
    "alt_deletion",
    "strand_snv",
    "partial_pair",
    "shift_gap",
    "near_gap",
    "deletion_REF",
    "carrier_noisy",
    "single_noise",
]


# Preserve the original analysis strata independently of the observed CIGAR.
REPORTING_GROUPS = {
    "carrier": {
        "inherited",
        "single",
        "shifted",
        "near_ALT",
        "upstream_ALT",
        "noise_ALT",
        "short_ALT",
        "short_noisy",
        "short_shifted",
        "balanced_gaps",
        "masked_ALT",
        "far_ALT",
        "alt_deletion",
        "shift_gap",
        "carrier_noisy",
        "single_noise",
    },
    "low_info": {
        "low_depth",
        "one_hp",
        "strand",
        "split_ps",
        "unphased",
        "one_reverse",
        "low_ratio",
        "partial_pair",
    },
    "unexpanded": {
        "clean",
        "upstream_REF",
        "near_REF",
        "noisy_REF",
        "short_REF",
        "realistic_REF",
        "strand_snv",
        "near_gap",
    },
    "shorter": {"contraction", "deletion_REF"},
    "cancellation": {"canceled"},
}


def target_length_insertion(paths, d):
    """Count a trial once, independent of scenario name or F05 decision."""
    for role in "FM":
        with pysam.AlignmentFile(paths[role]) as src:
            for read in src.fetch(CH):
                pos = read.reference_start
                for op, size in read.cigartuples:
                    if op == 1 and size == d and pos in (A, A + d):
                        return 1
                    if op in (0, 2, 3, 7, 8):
                        pos += size
    return 0


def one(job):
    seed, index = job
    result = []
    with tempfile.TemporaryDirectory() as t:
        root = Path(t)
        s, other, ref, specs, ins, neighbor = setup(root, index, seed)
        paths = {k: str(root / (k + ".bam")) for k in "CFM"}
        for case in CASES if seed == 504002 else EXTRA:
            source = "FM"[(index // 2) % 2]
            for role in "CFM":
                names = bam(
                    paths[role], role, s, other, ins, neighbor, case, source, index % 2
                )
                if role == "C":
                    child = names
            call = dict(
                chrom=CH,
                sample="C",
                pos0=A - 1,
                ref=s[A - 1],
                alt=s[A - 1] + ins,
                length=len(ins),
                basis="REFERENCE",
                type="INS",
                compatible_local_event_ids=["local"],
            )
            f = dict(
                start=A - 350,
                end=A + 350,
                delta=len(ins),
                event_id="local",
                child_sequence=other[A - 350 : A] + ins + other[A : A + 350],
                evidence={"0.08": {"novel_read_names": {"C": child}}},
            )
            f.update(sample="C", chrom=CH, type="INS", basis="PARENT_ALLELE")
            f["evidence"]["0.08"].update(
                status="RULE_PASS",
                reasons=[],
                incomplete_parents=[],
                target_support={"F": 0, "M": 0},
            )
            f["evidence"]["0.08"]["novel_read_names"].update(F=[], M=[])
            (group,) = [k for k, cases in REPORTING_GROUPS.items() if case in cases]
            observed = target_length_insertion(paths, len(ins))
            e = review_f05((call, ref, paths, specs, 0.08, "sim"), [f])
            audit = e.get("repeat_review", {})
            result.append(
                dict(
                    seed=seed,
                    index=index,
                    case=case,
                    reporting_group=group,
                    target_length_insertion=observed,
                    source=source,
                    length=len(ins),
                    strict=e.get("original_strict_tier", e["tier"]),
                    tier=e["tier"],
                    decision=audit.get("status", "NA"),
                    reason=audit.get("reason", ""),
                )
            )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    jobs = [(seed, i) for seed in (504002, 680371) for i in range(40)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [r for group in pool.map(one, jobs) for r in group]
    with args.output.open("x", newline="") as out:
        writer = csv.DictWriter(
            out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    print(
        len(rows), "trials;", sum(r["decision"] == "RESCUED" for r in rows), "rescued"
    )
    for key, value in [("reporting_group", k) for k in REPORTING_GROUPS] + [
        ("target_length_insertion", 1)
    ]:
        subset = [r for r in rows if r[key] == value]
        rescued = sum(r["decision"] == "RESCUED" for r in subset)
        print(f"{key}={value}: {rescued}/{len(subset)} rescued")


if __name__ == "__main__":
    main()
