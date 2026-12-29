"""Indexed origin review with both parents carrying the same baseline allele."""

import json
from copy import deepcopy

import pysam
import pytest

from minisv.trio_origin_review import FLAG, ROUTE, one_change
from minisv.trio_review import assign_tiers, review, review_cache
from tests.test_trio_review import ALT, make_inputs, prepare, write_calls

HC = "HIGH_CONFIDENCE_CANDIDATE"


def fixture(tmp_path, *, delta=50, target=3, depth=15, case=""):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    for sample in ("dad", "mom", "kid"):
        child = sample == "kid"
        gt = "0/1:100,150" if child else "0/0:100,100"
        if case == sample + "_partial":
            gt = "0/.:100"
        write_calls(inputs, sample, gt)
        vcf = inputs / (sample + ".sorted.vcf.gz")
        if delta != 50:
            with pysam.BGZFile(str(vcf)) as f:
                data = f.read().decode()
            variant = "A" * 50 + "G" * delta + "A" * (50 + min(delta, 0))
            data = data.replace("A" + ALT + ",", "A" + variant + ",").replace(
                "100,150", f"100,{100+delta}"
            )
            with pysam.BGZFile(str(vcf), "w") as f:
                f.write(data.encode())
            pysam.tabix_index(str(vcf), preset="vcf", force=True)
        path = inputs / (sample + ".bam")
        with pysam.AlignmentFile(path) as f:
            header = f.header
        with pysam.AlignmentFile(path, "wb", header=header) as f:
            for i in range(depth if child else 12):
                alt = (child and i < target) or (
                    case == sample + "_carrier" and i == 11
                )
                read = pysam.AlignedSegment(header)
                read.query_name = f"{sample}_{i}"
                if case == "alias" and child and i < 2:
                    read.query_name = ("movie/1/ccs", "movie/1/0_200")[i]
                read.reference_id = 0
                read.reference_start = 250 if alt and not child else 0
                read.flag = 0 if case == sample + "_strand" else 16 * (i % 2)
                if not child:
                    read.set_tag("PS", 100)
                    read.set_tag("HP", 1 + (i // 2) % 2)
                    if case == sample + "_hp":
                        read.set_tag("HP", 1)
                read.mapping_quality = 60
                if alt:
                    left = 350 - read.reference_start
                    right = (650 if child else 100) + min(0, delta)
                    read.query_sequence = "A" * left + "G" * delta + "A" * right
                    read.cigarstring = (
                        f"{left}M{abs(delta)}{'I' if delta>0 else 'D'}{right}M"
                    )
                else:
                    read.query_sequence = "A" * 1000
                    read.cigarstring = "1000M"
                if case == "missing" and sample == "dad" and i == 0:
                    read.query_sequence = None
                f.write(read)
        pysam.index(str(path))
    path, _ = prepare(inputs, tmp_path / "local")
    return path, inputs / "ref.fa"


@pytest.mark.parametrize("delta", [50, -50])
def test_origin_requires_batch_and_preserves_strict_audit(tmp_path, delta):
    path, ref = fixture(tmp_path, delta=delta)
    [row] = review_cache(path, ref)
    assert row["audit_flags"] == [FLAG]
    assert row["origin_review"]["status"] == "PENDING_FAMILY"
    [call] = assign_tiers([row])
    assert call["tier"] == HC and call["audit_flags"] == []
    assert call["original_strict_flags"] == [FLAG]
    assert call["original_strict_tier"] == "REVIEW_REQUIRED"
    assert call["origin_ambiguous"] and call["evidence_route"] == ROUTE
    assert call["origin_review"]["origin"] == "UNRESOLVED"
    assert call["origin_review"]["depth"] == 15
    assert len(call["origin_review"]["common"]) == 3
    assert assign_tiers([call])[0]["tier"] == HC
    sibling = dict(call, sample="sibling")
    [held] = assign_tiers([call], sibling_events=[sibling])
    assert held["tier"] != HC and held["same_sequence_siblings"] == ["sibling"]
    assert "evidence_route" not in held


@pytest.mark.parametrize(
    "case",
    [
        "dad_carrier",
        "mom_carrier",
        "dad_partial",
        "mom_partial",
        "dad_strand",
        "mom_strand",
        "kid_strand",
        "dad_hp",
        "mom_hp",
        "missing",
        "alias",
    ],
)
def test_origin_veto(tmp_path, case):
    path, ref = fixture(tmp_path, case=case)
    [row] = assign_tiers(review_cache(path, ref))
    assert row["tier"] != HC and "evidence_route" not in row
    if case.endswith("_carrier"):
        assert "PARENT_TARGET_SUPPORT" in row["local_recheck"]["reasons"]


@pytest.mark.parametrize(
    "options",
    [
        dict(delta=49),
        dict(depth=16),
        dict(target=13),
        dict(delta=-49),
    ],
)
def test_origin_boundaries(tmp_path, options):
    path, ref = fixture(tmp_path, **options)
    [row] = assign_tiers(review_cache(path, ref, minimum=30))
    assert row["tier"] == "REVIEW_REQUIRED" and row["audit_flags"] == [FLAG]


def test_nondefault_rate_or_changed_support_cannot_promote(tmp_path):
    path, ref = fixture(tmp_path)
    [old] = assign_tiers(review_cache(path, ref, rate=0.06))
    assert old["tier"] == "REVIEW_REQUIRED"
    [row] = review_cache(path, ref)
    stale = deepcopy(row)
    stale["flank_recheck"]["F"]["target"] = 1
    assert assign_tiers([stale])[0]["tier"] != HC
    [row] = assign_tiers([row, dict(row, sample="brother", origin_review=None)])[:1]
    assert row["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


def test_incomplete_cached_child_cannot_borrow_fresh_genotype(tmp_path):
    path, ref = fixture(tmp_path)
    local = json.loads(path.read_text())
    local["family"]["C"]["gt"][1] = None
    path.write_text(json.dumps(local))
    [row] = assign_tiers(review_cache(path, ref))
    assert row["tier"] != HC
    assert row["origin_review"]["reasons"] == ["INCOMPLETE_DIPLOID_FAMILY"]


@pytest.mark.parametrize("key", ["single_change_deltas", "parent_phase"])
def test_saved_promotion_needs_both_current_checks(tmp_path, key):
    path, ref = fixture(tmp_path)
    [row] = assign_tiers(review_cache(path, ref))
    assert row["tier"] == HC
    del row["origin_review"][key]
    [held] = assign_tiers([row])
    assert held["tier"] == "REVIEW_REQUIRED" and "evidence_route" not in held


def test_recheck_after_trgt_move_cannot_reuse_promotion(tmp_path):
    path, ref = fixture(tmp_path)
    [promoted] = assign_tiers(review_cache(path, ref))
    assert promoted["tier"] == HC
    local = json.loads(path.read_text())
    missing = tmp_path / "missing"
    local["source_directory"] = str(missing)
    rows, _ = review(local, [promoted], ref, local["source_bams"])
    assert "tier" not in rows[0] and "evidence_route" not in rows[0]
    [held] = assign_tiers(rows)
    assert held["tier"] == "REVIEW_REQUIRED"
    assert held["origin_review"]["reasons"] == ["TRGT_SOURCE_UNAVAILABLE"]
    path.write_text(json.dumps(local))
    [restored] = assign_tiers(review_cache(path, ref, trgt_directory=ref.parent))
    assert restored["tier"] == HC


@pytest.mark.parametrize("parent", ["dad", "mom"])
def test_partial_genotype_after_caching_blocks_promotion(tmp_path, parent):
    path, ref = fixture(tmp_path)
    write_calls(ref.parent, parent, "0/.:100")
    [held] = assign_tiers(review_cache(path, ref))
    assert held["tier"] == "REVIEW_REQUIRED"
    assert held["origin_review"]["reasons"] == ["INCOMPLETE_DIPLOID_FAMILY"]


def test_additional_siblings_are_family_specific(tmp_path):
    path, ref = fixture(tmp_path)
    [row] = review_cache(path, ref)
    unrelated = dict(row, family_id="other", sample="other_child")
    [call] = assign_tiers([row], sibling_events=[unrelated])
    assert call["tier"] == HC
    sib = dict(row, sample="sib", audit_flags=["LOCAL_RULE_NOT_PASSED"])
    [held] = assign_tiers([call], sibling_events=[sib])
    assert held["tier"] == "REVIEW_REQUIRED"
    assert held["origin_review"]["status"] == "HELD"
    assert held["same_sequence_siblings"] == ["sib"]
    assert assign_tiers([held])[0]["tier"] == "REVIEW_REQUIRED"


def test_tied_explanations_must_share_the_same_precursor():
    models = dict(C0="TTT", C1="AA", F0="AA", M0="AA", M1="CC")
    a = dict(
        paternal_child="C0",
        father="F0",
        maternal_child="C1",
        mother="M0",
        total_edit_distance=3,
    )
    b = dict(a, paternal_child="C1", maternal_child="C0")
    event = dict(child_sequence="TTT", delta=1)
    local = dict(models=models, transmissions=[a, b])
    assert one_change(local, event)
    b["mother"] = "M1"
    assert not one_change(local, event)
    models["M1"] = "TTT"
    assert not one_change(local, event)


@pytest.mark.parametrize("parent", ["dad", "mom"])
@pytest.mark.parametrize(
    "mode", ["partial", "absent", "split_ps", "core_only", "bad_ps", "both"]
)
def test_phase_evidence_in_each_window(tmp_path, parent, mode):
    _, ref = fixture(tmp_path)
    path = ref.parent / (parent + ".bam")
    with pysam.AlignmentFile(path) as src:
        reads = list(src)
        header = src.header
    for i, r in enumerate(reads):
        if mode == "absent" or (mode in ("partial", "both") and i == 0):
            r.set_tag("HP", None)
            r.set_tag("PS", None)
        elif mode == "partial":
            r.set_tag("HP", 2)
        elif mode == "split_ps":
            r.set_tag("PS", 100 + r.get_tag("HP"))
        elif mode == "bad_ps":
            r.set_tag("PS", "100")
        elif mode == "core_only":
            r.set_tag("HP", 1 if i < 10 else 2)
            if i >= 10:
                r.reference_start = 200
                r.query_sequence = "A" * 800
                r.cigarstring = "800M"
    with pysam.AlignmentFile(path, "wb", header=header) as dst:
        for r in reads:
            dst.write(r)
    pysam.index(str(path))
    cache, _ = prepare(ref.parent, tmp_path / "replayed")
    [row] = assign_tiers(review_cache(cache, ref))
    audit = row["origin_review"]
    if mode == "both":
        assert row["tier"] == HC and row["origin_ambiguous"]
        return
    assert row["tier"] == "REVIEW_REQUIRED" and row["audit_flags"] == [FLAG]
    assert audit["status"] == "HELD" and "evidence_route" not in row
    role = "F" if parent == "dad" else "M"
    assert role + "_FLANK_PHASE_COVERAGE_UNRESOLVED" in audit["reasons"]
    assert (role + "_CORE_PHASE_COVERAGE_UNRESOLVED" in audit["reasons"]) == (
        mode != "core_only"
    )


@pytest.mark.parametrize("sample", ["dad", "mom"])
@pytest.mark.parametrize("minor_depth", [0, 1, 2, 6])
def test_two_reads_per_parental_haplotype(tmp_path, sample, minor_depth):
    _, reference = fixture(tmp_path)
    path = reference.parent / (sample + ".bam")
    with pysam.AlignmentFile(path) as src:
        header, reads = src.header, list(src)
    assert len(reads) == 12
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, read in enumerate(reads):
            read.set_tag("HP", 2 if i < minor_depth else 1)
            out.write(read)
    pysam.index(str(path))
    cache, _ = prepare(reference.parent, tmp_path / "rechecked")
    [event] = assign_tiers(review_cache(cache, reference))
    assert event["origin_ambiguous"]
    expected = HC if minor_depth >= 2 else "REVIEW_REQUIRED"
    assert event["tier"] == expected
    role = "F" if sample == "dad" else "M"
    audit = event["origin_review"]
    for window in ("core", "flank"):
        assert audit["parent_phase"][role][window]["100"] == {
            "1": 12 - minor_depth,
            "2": minor_depth,
        }
    if minor_depth < 2:
        assert audit["status"] == "HELD" and event["audit_flags"] == [FLAG]


@pytest.mark.parametrize(
    "case", ["split_block", "short", "incompatible", "alias", "reverse"]
)
def test_minor_copy_cannot_pool_weak_evidence(tmp_path, case):
    _, ref = fixture(tmp_path)
    path = ref.parent / "mom.bam"
    with pysam.AlignmentFile(path) as src:
        header, reads = src.header, list(src)
    for i, read in enumerate(reads):
        read.set_tag("HP", 2 if i >= 10 else 1)
    last = reads[-1]
    if case == "split_block":
        last.set_tag("PS", 101)
    elif case == "short":
        last.reference_start = 200
        last.query_sequence = "A" * 800
        last.cigarstring = "800M"
    elif case == "incompatible":
        last.query_sequence = "A" * 300 + "T" * 100 + "A" * 600
    elif case == "alias":
        reads[-2].query_name = "movie/1/ccs"
        last.query_name = "movie/1/0_1000"
    else:
        # Only the reverse-strand read carries the erroneous HP2 label.
        reads[-2].set_tag("HP", 1)
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for read in reads:
            out.write(read)
    pysam.index(str(path))
    cache, _ = prepare(ref.parent, tmp_path / "rechecked")
    [row] = assign_tiers(review_cache(cache, ref))
    assert row["tier"] == "REVIEW_REQUIRED" and "evidence_route" not in row
    audit = row["origin_review"]
    counts = audit["parent_phase"]["M"]
    assert counts["core"]["100"]["2"] == (2 if case == "short" else 1)
    assert counts["flank"]["100"]["2"] == 1
    assert "M_FLANK_PHASE_COVERAGE_UNRESOLVED" in audit["reasons"]
    if case == "split_block":
        assert counts["flank"]["101"]["2"] == 1


@pytest.mark.parametrize("parent", ["dad", "mom"])
@pytest.mark.parametrize("precursor", [299, 410])
def test_supported_nonminimum_copy_changes_signed_delta(tmp_path, parent, precursor):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    for sample in ("dad", "mom", "kid"):
        second = 350 if sample == "kid" else precursor if sample == parent else 400
        gt = "1/2" if second != 400 else "1/1"
        write_calls(inputs, sample, f"{gt}:400,{second}")
        vcf = inputs / (sample + ".sorted.vcf.gz")
        with pysam.BGZFile(str(vcf)) as f:
            data = f.read().decode()
        data = data.replace(
            "A" + ALT + ",A" + "T" * 100,
            "A" * 401 + "," + "A" * (1 + (second if second != 400 else 350)),
        )
        with pysam.BGZFile(str(vcf), "w") as f:
            f.write(data.encode())
        pysam.tabix_index(str(vcf), preset="vcf", force=True)
        path = inputs / (sample + ".bam")
        with pysam.AlignmentFile(path) as src:
            header = src.header
        with pysam.AlignmentFile(path, "wb", header=header) as dst:
            for i in range(12):
                size = 400 if i < 6 else second
                r = pysam.AlignedSegment(header)
                r.query_name = f"{sample}_{i}"
                r.reference_id = 0
                r.reference_start = 0
                r.mapping_quality = 60
                r.flag = 16 * (i % 2)
                r.set_tag("HP", 1 + int(i >= 6))
                r.set_tag("PS", 100)
                r.query_sequence = "A" * (900 + size)
                r.cigarstring = f"350M{size-100}I650M"
                dst.write(r)
        pysam.index(str(path))
    cache, _ = prepare(inputs, tmp_path / "local")
    [row] = assign_tiers(review_cache(cache, inputs / "ref.fa"))
    assert row["delta"] == -50 and row["flank_recheck"]["C"]["specific"] == 6
    assert row["tier"] == "REVIEW_REQUIRED" and row["audit_flags"] == [FLAG]
    audit = row["origin_review"]
    assert audit["status"] == "HELD"
    assert audit["single_change_deltas"] == sorted([-50, 350 - precursor])
    assert "COMPETING_SIGNED_DELTA" in audit["reasons"]
    assert len(audit["common"]) == 6 and audit["other"] == 6
