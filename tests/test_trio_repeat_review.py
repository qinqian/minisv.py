"""Indexed regressions for the F05 repeat rescue route."""
import hashlib
import json
from copy import deepcopy

import pysam
import pytest

from minisv.trio_repeat_alleles import Competition, ambiguity, compare, shifts
from minisv.trio_repeat_review import review_f05
from tests.test_trio_phase_review import phased_trio


def repeat_job(root, length=36, **kwargs):
    job = phased_trio(root, length=length, repeat=True, **kwargs)
    call = job[0]
    call["compatible_local_event_ids"] = ["local"]
    with pysam.FastaFile(job[1]) as fa:
        seq = fa.fetch("chr1", 51, 751)
    variant = seq[:350] + call["alt"][1:] + seq[350:]
    local = dict(
        sample=call["sample"],
        event_id="local",
        chrom="chr1",
        type="INS",
        delta=length,
        start=51,
        end=751,
        basis="PARENT_ALLELE",
        child_sequence=variant,
        evidence={
            "0.08": dict(
                incomplete_parents=[],
                reasons=[],
                status="RULE_PASS",
                target_support={"F": 0, "M": 0},
                novel_read_names={"F": [], "M": [], "C": [f"C{i}" for i in range(6)]},
            )
        },
    )
    return job, local


@pytest.mark.parametrize("length", [30, 36, 49])
def test_repeat_rescue_and_unchanged_inputs(tmp_path, length):
    from minisv.trio_insertion import review_insertion

    job, local = repeat_job(tmp_path, length)
    source = deepcopy((job, local))

    def snapshot():
        return {p: hashlib.sha256(p.read_bytes()).digest() for p in tmp_path.iterdir()}

    before = snapshot()
    strict = review_insertion(job)
    result = review_f05(job, [local])
    assert result["original_strict_tier"] == strict["tier"]
    assert result["original_strict_flags"] == strict["audit_flags"]
    assert result["parent_placement_check"] == strict["parent_placement_check"]
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["evidence_route"] == "REPEAT_AWARE_RESCUE"
    assert result["audit_flags"] == []
    audit = result["repeat_review"]
    assert audit["status"] == "RESCUED", audit
    assert audit["local_event"] == local["event_id"]
    assert audit["shared"] == 6
    assert len(audit["supported_names"]) == 6
    assert set(audit["groups"]) == {"F", "M"}
    assert json.loads(json.dumps(result)) == review_f05(job, [local])
    assert source == (job, local)
    assert before == snapshot()


@pytest.mark.parametrize(
    "case",
    [
        "call_flag",
        "local_flag",
        "family",
        "no_family",
        "sibling",
        "sibling_flag",
        "duplicate_link",
        "stale_genotype",
        "missing_gt_check",
    ],
)
def test_no_rescue_across_upstream_veto(tmp_path, case):
    from minisv.trio_insertion import review_insertion

    job, local = repeat_job(tmp_path)
    records = [local]
    if case == "call_flag":
        job[0]["audit_flags"] = ["SHIFTED_PARENT_SUPPORT"]
    elif case == "local_flag":
        local["audit_flags"] = ["PARENT_TARGET_AFTER_FLANK_RECHECK"]
    elif case == "family":
        local["family_id"] = "another"
    elif case == "no_family":
        job = (*job[:-1], "")
    elif case == "sibling":
        records.append(dict(local, event_id="other", sample="sib"))
    elif case == "sibling_flag":
        job[0]["same_sequence_siblings"] = ["sib"]
    elif case == "duplicate_link":
        job[0]["compatible_local_event_ids"].append("local")
    elif case == "stale_genotype":
        local["local_recheck"] = dict(
            status="RULE_PASS", reasons=[], incomplete_parents=["M"]
        )
    elif case == "missing_gt_check":
        del local["evidence"]["0.08"]["incomplete_parents"]
    strict = review_insertion(job)
    result = review_f05(job, records)
    assert result["tier"] == strict["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["audit_flags"] == strict["audit_flags"]
    assert result["repeat_review"]["status"] == "HELD"
    assert "evidence_route" not in result


@pytest.mark.parametrize(
    "case",
    [
        "missing",
        "incomplete",
        "wrong_child",
        "wrong_family",
        "other_id",
        "different_sequence",
        "different_length",
        "duplicate",
        "parent_support",
        "missing_depth",
        "unknown",
    ],
)
def test_no_inference_from_ambiguous_local_match(tmp_path, case):
    job, local = repeat_job(tmp_path)
    ev = local["evidence"]["0.08"]
    records = [local]
    if case == "missing":
        records = []
    elif case == "incomplete":
        ev["incomplete_parents"] = ["F"]
    elif case == "wrong_child":
        ev["novel_read_names"]["C"][0] = "unexpected"
    elif case == "wrong_family":
        local["sample"] = "someone_else"
    elif case == "other_id":
        local["event_id"] = "another"
    elif case == "different_sequence":
        local["child_sequence"] = "C" * len(local["child_sequence"])
    elif case == "different_length":
        local["delta"] += 1
    elif case == "duplicate":
        records.append(deepcopy(local))
    elif case == "parent_support":
        ev.update(status="REVIEW", reasons=["PARENT_TARGET_SUPPORT"])
        ev["novel_read_names"]["M"] = ["M1"]
        ev["target_support"]["M"] = 1
    elif case == "missing_depth":
        ev.pop("target_support")
    elif case == "unknown":
        ev["reasons"] = ["UNKNOWN"]
    result = review_f05(job, records)
    assert result["repeat_review"]["status"] == "HELD"
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize(
    "problem", ["unphased", "split_blocks", "negative_ps", "low_quality"]
)
def test_no_phase_or_strand_shortcut(tmp_path, role, problem):
    job, local = repeat_job(tmp_path, role=role, problem=problem)
    result = review_f05(job, [local])
    assert result["repeat_review"]["status"] == "HELD"
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("flank", [49, 50, 199, 200])
def test_junction_boundaries(tmp_path, role, side, flank):
    from tests.test_trio_c3_only import add_junction_read

    job, local = repeat_job(tmp_path)
    add_junction_read(
        job, tmp_path, role, side, flank, False, insertion=job[0]["alt"][1:]
    )
    result = review_f05(job, [local])
    check = result["parent_placement_check"][role]
    assert result["repeat_review"]["status"] == "HELD"
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    if flank == 49:
        # F04 excludes this read here. A one-base rotation has 50 bp on both sides.
        assert check["short_names"] == check["full_names"] == []
        positions = {
            m["start"]
            for m in result["repeat_review"]["parent_junction_matches"]
            if m["name"] == "carrier" and m["role"] == role and m["flank"] == 50
        }
        assert 401 not in positions
        assert (402 if side == "left" else 400) in positions
    else:
        assert "carrier" in check["full_names" if flank == 200 else "short_names"]


def test_sv_length_stays_on_strict_path(tmp_path):
    job, local = repeat_job(tmp_path, 50)
    assert "repeat_review" not in review_f05(job, [local])


@pytest.mark.parametrize("length", [30, 34, 49, 50])
def test_marker_only_cases_return_exact_f04_result(tmp_path, length):
    from minisv.trio_insertion import review_insertion

    job = phased_trio(tmp_path, length=length)
    strict = review_insertion(job)
    assert strict["audit_flags"] == ["PARENT_ALLELE_COVERAGE_UNRESOLVED"]
    assert review_f05(job) == strict


def test_existing_high_confidence_is_untouched(tmp_path):
    from minisv.trio_insertion import review_insertion
    from tests.test_trio_insertion import fixture

    job = fixture(tmp_path)
    strict = review_insertion(job)
    assert strict["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert review_f05(job) == strict


def test_base_ambiguity_with_unambiguous_structure(tmp_path):
    job, local = repeat_job(tmp_path, problem="strand_error")
    result = review_f05(job, [local])
    assert not result["marker_assisted_review"]["parents_passed"]
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    report = result["repeat_review"]
    assert report["status"] == "RESCUED", report
    assert len(report["groups"]["F"][1]["hypotheses"]) == 2
    assert all(h["call"] == "REF" for h in report["groups"]["F"][1]["hypotheses"])


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize(
    "case", ["shifted", "adjacent", "balanced", "one_hp", "one_strand", "zmw"]
)
def test_parental_carrier_or_missing_evidence_is_held(tmp_path, role, case):
    job, local = repeat_job(tmp_path)
    bam = tmp_path / "altered.bam"
    ins = job[0]["alt"][1:]
    with pysam.AlignmentFile(job[2][role], "rb") as src, pysam.AlignmentFile(
        bam, "wb", template=src
    ) as dst:
        for i, t in enumerate(src):
            if case == "one_hp":
                t.set_tag("HP", 1)
            elif case == "one_strand" and i >= 6:
                t.flag = 0
            elif case == "zmw" and i < 2:
                t.query_name = f"movie/17/ccs/{i}"
            elif i == 0 and case in ("shifted", "adjacent", "balanced"):
                q = t.query_sequence
                if case == "shifted":
                    t.query_sequence = q[:437] + ins + q[437:]
                    t.cigarstring = "437M36I563M"
                if case == "adjacent":
                    t.query_sequence = q[:361] + "C" * 31 + q[361:401] + ins + q[401:]
                    t.cigarstring = "361M31I40M36I599M"
                if case == "balanced":
                    t.query_sequence = q[:401] + ins + q[401:511] + q[547:]
                    t.cigarstring = "401M36I110M36D453M"
                t.query_qualities = [35] * len(t.query_sequence)
            dst.write(t)
    pysam.index(str(bam))
    job[2][role] = str(bam)
    result = review_f05(job, [local])
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert result["repeat_review"]["status"] == "HELD"


def test_rotated_repeat_and_nonunique_anchor():
    x = "G" + "ACT" * 12 + "T"
    y = "G" + "ACT" * 22 + "T"
    assert list(shifts(x, y)) == [
        i for i in range(len(x) + 1) if y[:i] + y[i + 30 :] == x
    ]
    model = Competition(["A" * 400], 200, "A" * 30)
    assert model.score("A" * 430) == ("NO_PAIR", [])


@pytest.mark.parametrize("gap", [25, 780])
def test_shifted_parent_must_span_both_placements(tmp_path, gap):
    from minisv.trio_repeat_alleles import Hold
    from minisv.trio_repeat_review import _tract

    job, _ = repeat_job(tmp_path)
    with pysam.AlignmentFile(job[2]["F"]) as bam:
        read = next(bam.fetch("chr1", 0, 1000))
    seq = read.query_sequence
    unit = job[0]["alt"][1:]
    model = Competition([seq[51:751]], 350, unit)
    read.query_sequence = seq[:gap] + unit + seq[gap:]
    read.cigarstring = f"{gap}M{len(unit)}I{len(seq) - gap}M"
    with pytest.raises(Hold, match="shift_outside_tract"):
        _tract(read, 401, model, shifted=True)


def test_check_joint_column_hypotheses():
    ref = "ACGT" * 100
    ins = "C" * 36
    alt = ref[:200] + ins + ref[200:]
    obs = [ref, ref, ref[:12] + "C" + ref[13:], ref[:32] + "T" + ref[33:]]
    rows = ambiguity(obs, ref, [("base", 12), ("base", 32)], [ref], [alt])
    assert len(rows) == 4
    assert all(r["call"] == "REF" for r in rows)
    for seq in obs + [obs[2][:32] + obs[3][32:]]:
        added = seq[:200] + ins + seq[200:]
        assert compare(added, [ref], [alt])[2] == "ALT"
