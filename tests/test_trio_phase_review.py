from copy import deepcopy

import pysam
import pytest

from minisv.trio_insertion import review_insertion
from minisv.trio_phase_review import _with_phase_evidence, consensus, review_phase


def test_consensus_keeps_true_insertion_and_removes_single_read_error():
    seq = "ACGT" * 20
    rows = [seq, seq, seq, seq, seq[:30] + "TT" + seq[30:]]
    c = consensus(rows)
    assert c["sequence"] == seq
    assert c["ambiguous_columns"] == []
    inserted = seq[:30] + "A" * 34 + seq[30:]
    assert consensus([inserted] * 4)["sequence"] == inserted


def test_consensus_exposes_mixed_alleles():
    c = consensus(["AACCGG"] * 2 + ["AATCGG"] * 2)
    assert c["ambiguous_columns"]


def test_marker_review_does_not_erase_parent_target(monkeypatch):
    sequence = "ACGT" * 100
    target = sequence[:200] + "T" * 34 + sequence[200:]

    def phased(*args):
        groups = {
            (1, hp): [
                dict(name=f"{hp}.{i}", sequence=sequence, reverse=bool(i % 2))
                for i in range(4)
            ]
            for hp in (1, 2)
        }
        marker = dict(
            ps=1,
            pos0=501,
            alleles={
                str(hp): dict(names=[r["name"] for r in groups[(1, hp)]])
                for hp in (1, 2)
            },
        )
        return {r["name"]: r for rs in groups.values() for r in rs}, groups, [marker]

    monkeypatch.setattr("minisv.trio_phase_review.phase_groups", phased)
    e = dict(
        event_id="e",
        tier="INSUFFICIENT_OR_CONFLICTING_EVIDENCE",
        chrom="chr1",
        start=500,
        parent_paths=dict(F0=sequence, F1=sequence, M0=sequence, M1=sequence),
        child_sequence=target,
        audit_flags=[
            "PARENT_TARGET_AFTER_FLANK_RECHECK",
            "PARENT_ALLELE_COVERAGE_UNRESOLVED",
        ],
    )
    r = review_phase(e, dict(F="f", M="m"))
    assert all(v["passed"] for v in r["parents"].values())
    assert r["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in r["audit_flags"]


def test_missing_phase_markers_never_pass(monkeypatch):
    monkeypatch.setattr(
        "minisv.trio_phase_review.phase_groups", lambda *a: ({}, {}, [])
    )
    e = dict(
        event_id="e",
        tier="INSUFFICIENT_OR_CONFLICTING_EVIDENCE",
        chrom="chr1",
        start=500,
        parent_paths=dict(F0="ACGT"),
        child_sequence="ACGT" + "T" * 34,
        audit_flags=["PARENT_ALLELE_COVERAGE_UNRESOLVED"],
    )
    assert review_phase(e, dict(F="f", M="m"))["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


def test_hp_tags_without_direct_marker_link_never_pass(monkeypatch):
    sequence = "ACGT" * 100
    groups = {
        (1, hp): [
            dict(name=f"{hp}.{i}", sequence=sequence, reverse=bool(i % 2))
            for i in range(4)
        ]
        for hp in (1, 2)
    }
    marker = dict(
        ps=1, pos0=501, alleles={str(hp): dict(names=["other"]) for hp in (1, 2)}
    )
    monkeypatch.setattr(
        "minisv.trio_phase_review.phase_groups",
        lambda *a: (
            {r["name"]: r for rs in groups.values() for r in rs},
            groups,
            [marker],
        ),
    )
    e = dict(
        event_id="e",
        tier="INSUFFICIENT_OR_CONFLICTING_EVIDENCE",
        chrom="chr1",
        start=500,
        parent_paths=dict(F0=sequence, F1=sequence, M0=sequence, M1=sequence),
        child_sequence=sequence[:200] + "T" * 34 + sequence[200:],
        audit_flags=["PARENT_ALLELE_COVERAGE_UNRESOLVED"],
    )
    r = review_phase(e, dict(F="f", M="m"))
    assert r["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert all(
        "MARKER_LINKED_MOLECULES_INSUFFICIENT" in g["flags"]
        for p in r["parents"].values()
        for a in p["attempts"]
        for g in a["groups"]
    )


def test_phase_tags_from_excluded_alignments_are_ignored(tmp_path):
    from minisv.trio_phase_review import phase_groups

    bam = tmp_path / "phase.bam"
    with pysam.AlignmentFile(
        bam, "wb", header={"SQ": [dict(SN="chr1", LN=1000)]}
    ) as out:
        for flag, quality, hp in [(1024, 60, 1), (512, 60, 1), (0, 5, 1), (0, 60, 2)]:
            read = pysam.AlignedSegment()
            read.query_name = "one"
            read.reference_id = 0
            read.reference_start = 0
            read.query_sequence = "A" * 800
            read.cigarstring = "800M"
            read.mapping_quality = quality
            read.flag = flag
            read.set_tag("HP", hp)
            read.set_tag("PS", 10)
            out.write(read)
    pysam.index(str(bam))
    _, groups, _ = phase_groups(bam, "chr1", 100, 500)
    assert list(groups) == [(10, 2)]


def phased_trio(tmp_path, *, problem=None, role="F", length=34, repeat=False):
    from tests.test_trio_insertion import fixture

    job = fixture(tmp_path, father_snp=True, length=length, repeat=repeat)
    bams, haps = job[2:4]
    for parent in "FM":
        path = tmp_path / f"{parent}.phased.bam"
        with pysam.FastaFile(haps[parent + "1"]["fasta"]) as fa:
            alt = fa.fetch("ctg")
        with pysam.AlignmentFile(bams[parent]) as src, pysam.AlignmentFile(
            path, "wb", template=src
        ) as dst:
            for i, read in enumerate(src):
                hp = 1 if i < 6 else 2
                ps = 10
                case = problem if parent == role else None
                if case == "negative_ps":
                    ps = -1
                if case == "string_ps":
                    ps = "10"
                if case == "split_blocks" and hp == 2:
                    ps = 11
                if case != "unphased":
                    read.set_tag("HP", 3 - hp if case == "reversed_hp" else hp)
                    read.set_tag("PS", ps)
                seq = read.query_sequence
                # A phased SNP outside the primary window links reads to
                # two homologs even when their local sequences are identical.
                if hp == 2:
                    if case != "same_path":
                        seq = alt
                    base = "T" if seq[100] != "T" else "G"
                    seq = seq[:100] + base + seq[101:]
                if case == "strand_error" and hp == 2 and i == 7:
                    base = "A" if seq[320] != "A" else "C"
                    seq = seq[:320] + base + seq[321:]
                read.query_sequence = seq
                read.query_qualities = [19 if case == "low_quality" else 35] * len(seq)
                if case == "weak_nearest" and read.is_reverse:
                    qualities = read.query_qualities
                    qualities[300] = 5
                    read.query_qualities = qualities
                if case == "excluded_tag":
                    # An excluded record with the same name must not lend
                    # tags to the usable, unphased molecule.
                    read.mapping_quality = 255
                    dst.write(read)
                    read.mapping_quality = 60
                    read.set_tags([])
                dst.write(read)
        pysam.index(str(path))
        bams[parent] = str(path)
    return job


@pytest.mark.parametrize("length", [30, 34, 49, 50])
def test_indexed_f04_to_f05(tmp_path, length):
    job = phased_trio(tmp_path, length=length)
    event = review_insertion(job)
    original = deepcopy(event)
    assert event["audit_flags"] == ["PARENT_ALLELE_COVERAGE_UNRESOLVED"]
    result = _with_phase_evidence(event, *job[2:4])
    assert event == original
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["audit_flags"] == event["audit_flags"]
    assert "confidence_basis" not in result
    assert result["marker_assisted_review"]["parents_passed"]
    assert result["marker_assisted_review"]["audit_flags"] == event["audit_flags"]
    assert result["marker_assisted_review"]["child_consensus"]["passed"]
    assert result["variant_class"] == (
        "de_novo_SV" if length >= 50 else "de_novo_indel"
    )


@pytest.mark.parametrize(
    "problem",
    [
        "unphased",
        "split_blocks",
        "low_quality",
        "negative_ps",
        "string_ps",
        "excluded_tag",
        "strand_error",
    ],
)
@pytest.mark.parametrize("role", ["F", "M"])
def test_phase_evidence_must_be_usable(tmp_path, role, problem):
    job = phased_trio(tmp_path, role=role, problem=problem)
    event = review_insertion(job)
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert not result["marker_assisted_review"]["parents"][role]["passed"]


def test_two_groups_must_not_certify_one_of_two_distinct_paths(tmp_path):
    job = phased_trio(tmp_path, problem="same_path")
    event = review_insertion(job)
    assert event["audit_flags"] == ["PARENT_ALLELE_COVERAGE_UNRESOLVED"]
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize(
    "case",
    [
        "missing",
        "skipped",
        "inconclusive",
        "match",
        "short_names",
        "full_names",
        "shifted_names",
        "unresolved_names",
        "missing_paths",
        "missing_flanks",
        "changed_paths",
        "child_depth",
    ],
)
def test_incomplete_or_conflicting_f04_evidence_cannot_pass(tmp_path, case):
    job = phased_trio(tmp_path)
    event = review_insertion(job)
    bams, haps = job[2:4]
    audit = event["parent_placement_check"]["M"]
    if case == "missing":
        del event["parent_placement_check"]
    elif case == "missing_flanks":
        del event["flank_recheck"]
    elif case == "missing_paths":
        haps = {}
    elif case == "changed_paths":
        event["parent_paths"]["M0"] = "A" * 400
    elif case == "child_depth":
        event["flank_recheck"]["C"]["specific_names"] = ["C0", "C1"]
    elif case.endswith("_names"):
        audit[case] = ["carrier"]
    else:
        audit["status"] = case.upper()
    result = _with_phase_evidence(event, bams, haps)
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["audit_flags"] == event["audit_flags"]
    assert any(
        f.startswith("PHASE_") for f in result["marker_assisted_review"]["audit_flags"]
    )


@pytest.mark.parametrize(
    "flag",
    [
        "POSSIBLE_LOCAL_DUPLICATE",
        "INCOMPLETE_PARENT_GENOTYPE",
        "SHIFTED_PARENT_SUPPORT",
        "SHORT_JUNCTION_PARENT_SUPPORT",
        "PLACEMENT_CHECK_INCONCLUSIVE",
        "PARENT_TARGET_AFTER_FLANK_RECHECK",
    ],
)
def test_phase_cannot_remove_a_second_blocker(tmp_path, flag):
    job = phased_trio(tmp_path)
    event = review_insertion(job)
    event["audit_flags"].append(flag)
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert flag in result["audit_flags"]


@pytest.mark.parametrize(
    "case", ["new_short_carrier", "swapped_parents", "old_cache", "different_rate"]
)
def test_stale_placement_check_cannot_clear_readability(tmp_path, case):
    from tests.test_trio_c3_only import add_junction_read

    job = phased_trio(tmp_path)
    event = review_insertion(job)
    bams, haps = job[2:4]
    rate = job[4]
    if case == "new_short_carrier":
        add_junction_read(
            job, tmp_path, "M", "right", 50, False, insertion=job[0]["alt"][1:]
        )
        assert "SHORT_JUNCTION_PARENT_SUPPORT" in review_insertion(job)["audit_flags"]
    elif case == "swapped_parents":
        bams = dict(bams, F=bams["M"], M=bams["F"])
    elif case == "old_cache":
        event.pop("phase_inputs", None)
    else:
        rate = 0.09
    result = _with_phase_evidence(event, bams, haps, rate)
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert "PHASE_INPUT_MISMATCH" in result["marker_assisted_review"]["audit_flags"]


@pytest.mark.parametrize("role", ["F", "M"])
def test_fresh_short_junction_veto_survives_phase(tmp_path, role):
    from tests.test_trio_c3_only import add_junction_read

    job = phased_trio(tmp_path)
    add_junction_read(
        job, tmp_path, role, "right", 50, False, insertion=job[0]["alt"][1:]
    )
    event = review_insertion(job)
    assert "SHORT_JUNCTION_PARENT_SUPPORT" in event["audit_flags"]
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["parent_placement_check"][role]["short_names"] == ["carrier"]


def test_bam_alias_and_invalid_rate_are_rejected(tmp_path):
    job = phased_trio(tmp_path)
    event = review_insertion(job)
    bams, haps = job[2:4]
    with pytest.raises(ValueError, match="Distinct BAM"):
        _with_phase_evidence(event, dict(bams, M=bams["F"]), haps)
    with pytest.raises(ValueError, match="error rate"):
        _with_phase_evidence(event, bams, haps, rate=1)


def test_json_round_trip_and_second_application(tmp_path):
    import json

    job = phased_trio(tmp_path)
    event = json.loads(json.dumps(review_insertion(job)))
    rerun = _with_phase_evidence(event, *job[2:4])
    assert rerun["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert rerun["audit_flags"] == event["audit_flags"]
    assert _with_phase_evidence(rerun, *job[2:4]) == rerun


@pytest.mark.parametrize(
    "field,value", [("type", "DEL"), ("basis", "PARENT_ALLELE"), ("audit_flags", [])]
)
def test_outside_reference_insertions_is_noop(field, value):
    event = dict(
        type="INS",
        basis="REFERENCE",
        tier="INSUFFICIENT_OR_CONFLICTING_EVIDENCE",
        audit_flags=["PARENT_ALLELE_COVERAGE_UNRESOLVED"],
    )
    event[field] = value
    assert _with_phase_evidence(event, {}, {}) == event


@pytest.mark.parametrize(
    "field,value",
    [("chrom", "chrX"), ("delta", 29), ("end", 402), ("child_sequence", "<INS>")],
)
def test_incompatible_target_is_not_reclassified(tmp_path, field, value):
    job = phased_trio(tmp_path)
    event = review_insertion(job)
    event[field] = value
    assert _with_phase_evidence(event, *job[2:4]) == event


def test_one_sided_nearest_marker_does_not_hide_a_linked_marker(tmp_path):
    job = phased_trio(tmp_path, problem="weak_nearest")
    event = review_insertion(job)
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    father = result["marker_assisted_review"]["parents"]["F"]
    assert {g["marker_pos0"] for g in father["attempts"][0]["groups"]} == {100}


def test_parent_only_review_cannot_report_final_high_confidence(tmp_path):
    job = phased_trio(tmp_path)
    event = review_insertion(job)
    audit = review_phase(event, job[2])
    assert audit["parents_passed"]
    assert audit["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize(
    "problem", ["single_child_strand", "mixed_child", "wrong_child", "reversed_hp"]
)
def test_child_consensus_and_hp_orientation(tmp_path, problem):
    job = phased_trio(tmp_path, problem=problem)
    path = tmp_path / "test_child.bam"
    with pysam.AlignmentFile(job[2]["C"]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for i, read in enumerate(src):
            if problem == "single_child_strand":
                read.flag = 0
            if (problem == "wrong_child" and i < 6) or (
                problem == "mixed_child" and i in (1, 3)
            ):
                seq = read.query_sequence
                base = "A" if seq[410] != "A" else "C"
                read.query_sequence = seq[:410] + base + seq[411:]
            dst.write(read)
    pysam.index(str(path))
    job[2]["C"] = str(path)
    event = review_insertion(job)
    result = _with_phase_evidence(event, *job[2:4])
    assert result["tier"] == event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["marker_assisted_review"]["child_consensus"]["passed"] == (
        problem == "reversed_hp"
    )
