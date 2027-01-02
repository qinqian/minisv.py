import pysam
import pytest

from minisv.trio_review import assign_tiers, review_cache
from tests.test_trio_origin_review import fixture
from tests.test_trio_review import prepare


@pytest.mark.parametrize("parent", ["dad", "mom"])
@pytest.mark.parametrize("tag,value", [("HP", 1), ("PS", 999)])
def test_repeated_phase_tag_does_not_complete_weak_parent(tmp_path, parent, tag, value):
    _, ref = fixture(tmp_path)
    path = ref.parent / (parent + ".bam")
    with pysam.AlignmentFile(path) as src:
        hdr, reads = src.header, list(src)
    with pysam.AlignmentFile(path, "wb", header=hdr) as out:
        for i, r in enumerate(reads):
            r.set_tag("HP", 2 if i < 2 else 1)
            if i == 0:
                r.set_tag(tag, value, replace=False)
            out.write(r)
    pysam.index(str(path))
    cache, _ = prepare(ref.parent, tmp_path / "rechecked")
    [e] = assign_tiers(review_cache(cache, ref))
    assert e["tier"] == "REVIEW_REQUIRED"
    role = "F" if parent == "dad" else "M"
    assert all(
        e["origin_review"]["parent_phase"][role][w]["100"]["2"] == 1
        for w in ("core", "flank")
    )


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("tag", ["HP", "PS"])
def test_duplicate_tags_cannot_complete_deletion_coverage(tmp_path, role, tag):
    from minisv.trio_c3_only import review_deletion
    from tests.test_trio_c3_only import calls, fixture, rewrite_reads

    ref, bams = fixture(tmp_path)

    def duplicate(i, r):
        r.set_tag("HP", 2 if i == 0 else 1)
        r.set_tag("PS", 100)
        if i == 0:
            r.set_tag(tag, 1, replace=False)

    rewrite_reads(bams, role, tmp_path, duplicate)
    event = review_deletion((calls(), ref, bams, 0.08, "family"))
    assert "PARENT_HAPLOTYPE_COVERAGE_UNRESOLVED" in event["audit_flags"]
    assert event["tier"] == "REVIEW_REQUIRED"
