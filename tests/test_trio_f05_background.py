"""Indexed F05 regressions for sequence identity and equivalent placements."""
import pysam
import pytest

from minisv.trio_insertion import review_insertion
from minisv.trio_repeat_review import review_f05
from tests.test_trio_repeat_review import repeat_job


def test_f03_and_child_consensus_must_share_a_background(tmp_path):
    job, local = repeat_job(tmp_path, length=34)
    control = review_f05(job, [local])
    assert control["repeat_review"]["status"] == "RESCUED"
    child = control["marker_assisted_review"]["child_consensus"]
    assert child["passed"] and "F1" not in child["matched_backgrounds"]

    assert control["repeat_review"]["common_backgrounds"] == ["F0", "M0", "M1"]
    assert control["repeat_review"]["shared_bases"] == 434
    with pysam.FastaFile(job[3]["F1"]["fasta"]) as fa:
        bg = fa.fetch("ctg", local["start"], local["end"])
    i = job[0]["pos0"] + 1 - local["start"]
    expanded = bg[:i] + job[0]["alt"][1:] + bg[i:]
    pairs = zip(expanded, local["child_sequence"], strict=True)
    assert sum(x != y for x, y in pairs) == 1
    other = dict(local, event_id="F1_expanded", child_sequence=expanded)
    call = dict(job[0], compatible_local_event_ids=[other["event_id"]])
    changed = (call, *job[1:])
    strict = review_insertion(changed)
    result = review_f05(changed, [other])
    assert result["repeat_review"]["status"] == "HELD"
    assert result["repeat_review"]["reason"] == "no_common_background"
    assert result["repeat_review"]["local_backgrounds"] == ["F1"]
    assert result["repeat_review"]["common_backgrounds"] == []
    assert "evidence_route" not in result
    for key in ("tier", "audit_flags", "parent_placement_check"):
        assert result[key] == strict[key]


@pytest.mark.parametrize("bad", ["unresolved", "wrong_offset", "disagree"])
def test_unresolved_or_discordant_overlap_keeps_strict_result(
    tmp_path, monkeypatch, bad
):
    from minisv import trio_repeat_review as rr

    job, local = repeat_job(tmp_path, length=34)
    strict = review_insertion(job)
    original = rr.assembly_paths

    def projected(*args, **kwargs):
        paths, origins = original(*args, **kwargs)
        if bad == "unresolved":
            return None, {}
        if bad == "wrong_offset":
            s, i = paths["F0"]
            paths["F0"] = s, i + 1
        if bad == "disagree":
            for k in ("F0", "M0", "M1"):
                s, i = paths[k]
                paths[k] = s[:i] + "T" + s[i + 1 :], i
        return paths, origins

    if bad == "disagree":
        i = job[0]["pos0"] + 1 - local["start"] + 34
        s = local["child_sequence"]
        assert s[i] != "T"
        local["child_sequence"] = s[:i] + "T" + s[i + 1 :]
    monkeypatch.setattr(rr, "assembly_paths", projected)
    result = review_f05(job, [local])
    assert result["repeat_review"]["status"] == "HELD"
    for key in ("tier", "audit_flags", "parent_placement_check"):
        assert result[key] == strict[key]


def test_partial_catalog_overlap_keeps_all_tied_paths(tmp_path):
    job, local = repeat_job(tmp_path, length=34)
    local["end"] -= 153
    local["child_sequence"] = local["child_sequence"][:-153]
    report = review_f05(job, [local])["repeat_review"]
    assert report["status"] == "RESCUED"
    assert report["shared_bases"] == 431
    assert report["common_backgrounds"] == ["F0", "M0", "M1"]


def edge_job(root, offset):
    job, local = repeat_job(root, length=34)
    path = root / "child-edge.bam"
    with pysam.AlignmentFile(job[2]["C"]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for read in src:
            if read.query_name == "C0":
                # A second insertion at 620 enters the right flank at +20.
                q = read.query_sequence
                read.query_sequence = q[:654] + "G" * 45 + q[654:]
                read.cigarstring = "401M34I219M45I380M"
            dst.write(read)
    pysam.index(str(path))
    job[2]["C"] = str(path)
    with pysam.FastaFile(job[1]) as fa:
        ref = fa.fetch("chr1", 400 + offset, 401 + offset)
    ins = job[0]["alt"][1:]
    shift = offset % len(ins)
    call = dict(job[0], pos0=400 + offset, ref=ref, alt=ref + ins[shift:] + ins[:shift])
    return (call, *job[1:]), local


@pytest.mark.parametrize("offset", [0, 19, 20, 34, 67])
def test_equivalent_placements_require_same_six_molecules(tmp_path, offset):
    job, local = edge_job(tmp_path, offset)
    strict = review_insertion(job)
    result = review_f05(job, [local])
    report = result["repeat_review"]
    assert report["status"] == "RESCUED", report
    assert report["shared"] == 6
    assert report["common_backgrounds"] == ["F0", "M0", "M1"]
    assert result["parent_placement_check"] == strict["parent_placement_check"]
    if offset >= 20:
        assert report["original_shared"] == 5
        assert report["normalized_start"] == 401
        assert report["normalized_review"]["shared"] == 6
        assert set(report["normalized_child_names"]) == {f"C{i}" for i in range(6)}


def test_canonical_child_does_not_override_parent_junction(tmp_path):
    from tests.test_trio_c3_only import add_junction_read

    job, local = edge_job(tmp_path, 20)
    add_junction_read(
        job,
        tmp_path,
        "F",
        "left",
        50,
        False,
        insertion=local["child_sequence"][350:384],
    )
    strict = review_insertion(job)
    result = review_f05(job, [local])
    assert strict["parent_placement_check"]["F"]["short_names"] == ["carrier"]
    assert result["repeat_review"]["status"] == "HELD"
    for key in ("tier", "audit_flags", "parent_placement_check"):
        assert result[key] == strict[key]


@pytest.mark.parametrize("case", ["foreign", "extra", "one_snp"])
def test_left_alignment_cannot_replace_local_support_or_sequence(tmp_path, case):
    job, local = edge_job(tmp_path, 20)
    names = local["evidence"]["0.08"]["novel_read_names"]["C"]
    if case == "foreign":
        names[0] = "unknown"
    elif case == "extra":
        names.append("unknown")
    else:
        with pysam.FastaFile(job[3]["F1"]["fasta"]) as fa:
            seq = fa.fetch("ctg", local["start"], local["end"])
        local["child_sequence"] = (
            seq[:350] + local["child_sequence"][350:384] + seq[350:]
        )
    strict = review_insertion(job)
    result = review_f05(job, [local])
    assert result["repeat_review"]["status"] == "HELD"
    assert "evidence_route" not in result
    for key in ("tier", "audit_flags", "parent_placement_check"):
        assert result[key] == strict[key]
