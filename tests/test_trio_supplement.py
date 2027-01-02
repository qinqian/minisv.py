"""Boundaries of the optional native strict replay."""

import random

import pysam
import pytest

from minisv import trio_supplement as sup
from minisv.trio_linked import bilateral
from minisv.trio_pipeline import validate


def _fixture(root, mode):
    size, pos = 16000, 8000
    seq = "".join(random.Random(53).choices("ACGT", k=size))
    ins = "GATCA" * 10
    ref = root / "ref.fa"
    ref.write_text(">chr1\n" + seq + "\n")
    pysam.faidx(str(ref))
    models = {}
    haps = {}
    for key in ("F0", "F1", "M0", "M1"):
        bases = list(seq)
        cs = []
        last = 0
        if key.endswith("1"):
            for j in (8101, 13201, 13301, 13401, 13501, 13601):
                bases[j] = "A" if seq[j] != "A" else "C"
                cs.append(f":{j-last}*{seq[j].lower()}{bases[j].lower()}")
                last = j + 1
        cs.append(f":{size-last}")
        models[key] = "".join(bases)
        fa = root / (key + ".fa")
        fa.write_text(">ctg\n" + models[key] + "\n")
        pysam.faidx(str(fa))
        paf = fa.with_suffix(".paf")
        paf.write_text(
            f"ctg\t{size}\t0\t{size}\t+\tchr1\t{size}\t0\t{size}\t{size}\t{size}\t60\tcs:Z:{''.join(cs)}\n"
        )
        haps[key] = dict(fasta=str(fa), paf=str(paf))
    bams = {}
    for role in "CFM":
        path = root / (role + ".bam")
        with pysam.AlignmentFile(
            str(path), "wb", header={"SQ": [{"SN": "chr1", "LN": size}]}
        ) as bam:
            for i in range(10):
                r = pysam.AlignedSegment()
                r.query_name = f"{role}/{i}/ccs"
                if mode == "duplicate" and role == "F" and i == 9:
                    r.query_name = "F/8/0_16000"
                r.reference_id = 0
                r.reference_start = 0
                r.mapping_quality = 60
                r.flag = 16 if i % 2 else 0
                model = seq if role == "C" else models[role + str(i // 5)]
                if (role == "C" and i < 6) or (
                    role == "M" and mode == "parent" and i == 0
                ):
                    r.query_sequence = model[:pos] + ins + model[pos:]
                    r.cigartuples = [(0, pos), (1, 50), (0, size - pos)]
                else:
                    r.query_sequence = model
                    r.cigartuples = [(0, size)]
                bam.write(r)
        pysam.index(str(path))
        bams[role] = str(path)
    call = dict(
        sample="kid",
        type="INS",
        basis="REFERENCE",
        chrom="chr1",
        pos0=pos - 1,
        ref=seq[pos - 1],
        alt=seq[pos - 1] + ins,
        length=50,
        record_ids=["r"],
        event_id="e",
    )
    return call, str(ref), bams, haps, 0.08, "family"


@pytest.mark.parametrize(
    "mode",
    ["pass", "duplicate", "one_window", "parent", "sibling", "local", "equivalent"],
)
def test_indexed_readability(tmp_path, mode, monkeypatch):
    job = _fixture(tmp_path, mode)
    old = sup.review_insertion(job)
    if mode == "one_window":
        monkeypatch.setattr(sup, "WINDOWS", ((1000, 6000),))
    if mode == "sibling":
        job[0]["same_sequence_siblings"] = ["brother"]
    if mode == "local":
        job[0]["overlapping_local_loci"] = ["repeat"]
    if mode == "equivalent":
        job[0]["retry_local_overlap"] = True
    if mode == "parent":
        assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in old["audit_flags"]
    elif mode == "duplicate":
        assert "NONINDEPENDENT_MOLECULES" in old["audit_flags"]
        assert sup.COVERAGE in old["audit_flags"]
    else:
        assert old["audit_flags"] == [sup.COVERAGE]
    new = sup._supplement_one((old, job))
    if mode == "pass":
        assert new["tier"] == sup.HC and new["audit_flags"] == []
        audit = new["supplemental_review"]
        assert audit["original_records"] == [old]
        assert len(audit["passing_windows"]) == 2
    else:
        assert new is old and old["tier"] != sup.HC


def test_sibling_in_family_index_cannot_be_retried(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    job = _fixture(tmp_path, "pass")
    old = sup.review_insertion(job)
    sibling = (dict(job[0], sample="sib", event_id="sib.ins"), *job[1:])
    with ThreadPoolExecutor(1) as pool:
        assert sup.supplement_insertions([old], [job, sibling], pool) == [old]


def test_distinct_molecule_support_per_path():
    a = {"names": ["movie/1/ccs", "movie/2/ccs", "movie/3/ccs"]}
    b = {"names": ["movie/1/0_1300", "movie/4/ccs", "movie/5/ccs"]}
    assert not sup._disjoint({"F": [a, b], "M": [a, b]})
    b["names"][0] = "movie/4/0_1300"
    assert not sup._disjoint({"F": [a, b], "M": [a, b]})
    b["names"][0] = "movie/6/ccs"
    assert sup._disjoint({"F": [a, b], "M": [a, b]})


@pytest.mark.parametrize(
    "gap,reverse,ok", [(49, False, False), (50, False, True), (50, True, False)]
)
def test_each_flank_must_reject_competitor(gap, reverse, ok):
    paths = [("C0", "F0", "C1", "M0"), ("C0", "F1", "C1", "M0")]
    base = dict(C0="A", C1="G", M0="G", F0="A", F1="G")
    other = dict(base, F0="G", F1="A") if reverse else base
    sites = [(1, base), (51, base), (1000, other), (1000 + gap, other)]
    assert (bilateral(paths, sites, 400, 700)[0] == paths[0]) == ok
    assert bilateral(paths, sites[:2], 400, 700)[0] is None


@pytest.mark.parametrize(
    "delta,ok", [(29, False), (-55, False), (40, False), (60, True)]
)
def test_no_direction_flip_or_below_minimum(delta, ok):
    assert sup._changed_length([dict(delta=40)], delta) == ok


@pytest.mark.parametrize("bad", ["false", 1, None])
def test_reject_non_boolean(bad):
    with pytest.raises(ValueError, match="supplemental_review"):
        validate(dict(supplemental_review=bad))


def test_sibling_even_when_locus_id_differs():
    row = dict(
        family_id="f",
        chrom="chr1",
        start=300,
        end=900,
        child_sequence="AC",
        sample="kid",
        tier=sup.HC,
        audit_flags=[],
        type="INS",
        basis="PARENT_ALLELE",
        trid="locus",
        child_model="C0",
    )
    sibling = dict(row, sample="sib", trid="other")
    assert sup.reassess([row], [row, sibling], {}, None, [], 1) == [row]
