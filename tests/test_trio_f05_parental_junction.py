"""Indexed parental vetoes at equivalent repeat boundaries."""
import pysam
import pytest

from minisv.trio_insertion import review_insertion
from minisv.trio_repeat_review import review_f05
from tests.test_trio_f05_background import edge_job


def add_parent(
    job, root, role, *, left=50, right=250, offset=34, unrelated=False, reverse=False
):
    call, ref, bams = job[:3]
    with pysam.FastaFile(ref) as fa:
        s = fa.fetch("chr1")
    i = call["pos0"] + 1
    j = 401 + offset
    expanded = s[:i] + call["alt"][1:] + s[i:]
    ins = expanded[j : j + 34]
    assert s[:j] + ins + s[j:] == expanded
    if unrelated:
        ins = "G" * 34
    path = root / "parent.bam"
    with pysam.AlignmentFile(bams[role]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for read in src:
            dst.write(read)
        carrier = pysam.AlignedSegment(src.header)
        carrier.query_name = "carrier"
        carrier.reference_id = src.get_tid("chr1")
        carrier.reference_start = j - left
        carrier.mapping_quality = 60
        carrier.flag = 16 if reverse else 0
        carrier.cigarstring = f"{left}M34I{right}M"
        carrier.query_sequence = s[j - left : j] + ins + s[j : j + right]
        dst.write(carrier)
    pysam.index(str(path))
    bams[role] = str(path)
    return dict(call, pos0=j - 1, ref=s[j - 1], alt=s[j - 1] + ins)


def assert_held(job, local):
    strict = review_insertion(job)
    result = review_f05(job, [local])
    assert result["repeat_review"]["status"] == "HELD"
    for key in ("tier", "audit_flags", "parent_placement_check"):
        assert result[key] == strict[key]
    assert "evidence_route" not in result
    return result["repeat_review"]


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("offset", [0, 20])
def test_equivalent_parental_junction_blocks_rescue(tmp_path, role, offset):
    job, local = edge_job(tmp_path, offset)
    assert review_f05(job, [local])["repeat_review"]["status"] == "RESCUED"
    other = add_parent(job, tmp_path, role)
    witness = review_f05((other, *job[1:]), [local])
    assert witness["parent_placement_check"][role]["short_names"] == ["carrier"]
    assert witness["repeat_review"]["status"] == "HELD"
    report = assert_held(job, local)
    assert report["reason"] == "parent_junction_match"
    assert (
        report["parent_junction_matches"]
        == witness["repeat_review"]["parent_junction_matches"]
    )
    assert (
        dict(role=role, name="carrier", start=435, flank=50, alt_distance=0)
        in report["parent_junction_matches"]
    )


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("flank", [50, 200])
def test_reverse_read_and_left_shift(tmp_path, role, flank):
    job, local = edge_job(tmp_path, 67)
    add_parent(job, tmp_path, role, left=250, right=flank, offset=13, reverse=True)
    report = assert_held(job, local)
    assert (
        dict(role=role, name="carrier", start=414, flank=flank, alt_distance=0)
        in report["parent_junction_matches"]
    )


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("case", ["too_short", "unrelated"])
def test_no_sequence_witness(tmp_path, role, case):
    job, local = edge_job(tmp_path, 20)
    if case == "too_short":
        add_parent(job, tmp_path, role, left=49, right=49)
    else:
        add_parent(job, tmp_path, role, unrelated=True)
    result = review_f05(job, [local])
    assert result["repeat_review"]["parent_junction_matches"] == []
    if case == "too_short":
        assert result["repeat_review"]["status"] == "RESCUED"
    else:
        # The unrelated 34G sequence fits neither path. It is not a carrier
        # and does not establish a 10-edit advantage for the unexpanded path.
        assert result["repeat_review"]["reason"] == "parent_junction_unresolved"
        assert (
            result["repeat_review"]["parent_junction_unresolved"][0]["reason"]
            == "insufficient_ref_margin"
        )


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("case", ["N", "missing", "duplicate", "adjacent", "excluded"])
def test_inconclusive_is_not_negative_or_a_match(tmp_path, role, case):
    job, local = edge_job(tmp_path, 0)
    other = add_parent(job, tmp_path, role, right=50)
    path = tmp_path / "altered.bam"
    with pysam.AlignmentFile(job[2][role]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for t in src:
            if t.query_name == "carrier":
                s = t.query_sequence
                if case == "N":
                    t.query_sequence = s[:55] + "N" + s[56:]
                elif case == "missing":
                    t.query_sequence = None
                elif case == "duplicate":
                    dst.write(t)
                elif case == "adjacent":
                    t.query_sequence = s[:20] + "T" * 14 + s[20:]
                    t.cigarstring = "20M14I30M34I50M"
                else:
                    t.flag = 1024
                    t.query_sequence = None
            dst.write(t)
    pysam.index(str(path))
    job[2][role] = str(path)
    for shifted in (job, (other, *job[1:])):
        if case == "excluded":
            assert review_f05(shifted, [local])["repeat_review"]["status"] == "RESCUED"
            continue
        report = assert_held(shifted, local)
        assert report["parent_junction_matches"] == []
        assert report["reason"] == "parent_junction_unresolved"
        (witness,) = report["parent_junction_unresolved"]
        assert (
            witness["role"],
            witness["name"],
            witness["start"],
            witness["flank"],
        ) == (role, "carrier", 435, 50)


@pytest.mark.parametrize(
    "case",
    [
        "depth",
        "novel",
        "minimum",
        "c3_names",
        "c3_locus",
        "recheck",
        "missing_counts",
        "bad_names",
        "boolean_count",
        "valid",
    ],
)
def test_link_and_counts_must_agree_with_f03(tmp_path, case):
    from copy import deepcopy

    job, local = edge_job(tmp_path, 20)
    local.update(trid="catalog", minimum_variant_length=30, branches=["LOCAL_SEQUENCE"])
    ev = local["evidence"]["0.08"]
    ev.update(depth=dict(C=12, F=12, M=12), novel_support=dict(C=6, F=0, M=0))
    ev["target_support"]["C"] = 6
    job[0].update(
        records=[dict(names=["C0", "C2"])], overlapping_local_loci=["catalog"]
    )
    if case == "depth":
        ev["depth"]["F"] = 9
    elif case == "novel":
        ev["novel_support"]["C"] = 5
    elif case == "minimum":
        local["minimum_variant_length"] = 50
    elif case == "c3_names":
        job[0]["records"][0]["names"] = ["C0", "other"]
    elif case == "c3_locus":
        job[0]["overlapping_local_loci"] = ["other"]
    elif case == "recheck":
        local["local_recheck"] = deepcopy(ev)
        local["local_recheck"]["target_support"]["M"] = 1
    elif case == "missing_counts":
        del ev["novel_support"], ev["depth"]
    elif case == "bad_names":
        ev["novel_read_names"] = ["wrong_type"]
    elif case == "boolean_count":
        ev["target_support"]["M"] = False
    else:
        assert review_f05(job, [local])["repeat_review"]["status"] == "RESCUED"
        return
    assert_held(job, local)


def test_unresolved_extended_projection_cannot_promote(tmp_path, monkeypatch):
    from minisv import trio_repeat_review as rr

    job, local = edge_job(tmp_path, 0)
    project = rr.assembly_paths

    def missing(haplotypes, chrom, left, right, anchor, **kwargs):
        if 400 < right - left < 700:
            return None, {}
        return project(haplotypes, chrom, left, right, anchor, **kwargs)

    monkeypatch.setattr(rr, "assembly_paths", missing)
    report = assert_held(job, local)
    assert report["reason"] == "junction_projection_unresolved"
    assert "parent_junction_matches" not in report
