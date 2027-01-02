"""A disputed alignment must not contribute a phase vote on any review path."""
import pysam
import pytest

from minisv.trio_repeat_review import review_f05
from minisv.trio_structural import review_structural
from tests.test_trio_repeat_review import repeat_job
from tests.test_trio_structural_confidence import phased_split_fixture


@pytest.mark.parametrize("route", ["F05", "INV", "BND"])
@pytest.mark.parametrize("parent", ["F", "M"])
@pytest.mark.parametrize("tag", ["HP", "PS"])
@pytest.mark.parametrize("reverse", [False, True])
def test_disputed_parent_phase(tmp_path, route, parent, tag, reverse):
    if route == "F05":
        job, local = repeat_job(tmp_path, length=34)
        bams = job[2]

        def check():
            return review_f05(job, [local])

    else:
        event, ref, bams = phased_split_fixture(tmp_path, route)

        def check():
            return review_structural((event, ref, bams, 0.08, "strict_v1"))

    assert check()["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    path = tmp_path / "disputed.bam"
    with pysam.AlignmentFile(bams[parent]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for read in src:
            if read.get_tag("HP") == 2:
                values = [read.get_tag(tag), 1 if tag == "HP" else 11]
                if reverse:
                    values.reverse()
                read.set_tag(tag, values[0])
                read.set_tag(tag, values[1], replace=False)
            dst.write(read)
    pysam.index(str(path))
    bams[parent] = str(path)
    assert check()["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
