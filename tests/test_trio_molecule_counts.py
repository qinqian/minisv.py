import gzip

import pysam
import pytest

from minisv.trio_locus import filter_locus


def inputs(p, names, qualities):
    bam = p / "reads.bam"
    with pysam.AlignmentFile(
        bam, "wb", header={"SQ": [{"SN": "chr1", "LN": 5000}]}
    ) as dest:
        for name, q in zip(names, qualities, strict=True):
            r = pysam.AlignedSegment()
            r.query_name = name
            r.reference_id, r.reference_start = 0, 100
            r.mapping_quality = q
            r.cigarstring = "100M100I300M"
            r.query_sequence = "A" * 500
            dest.write(r)
    pysam.index(str(bam))
    vcf = p / "candidate.vcf"
    vcf.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t200\tid\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=100;RNAMES="
        + ",".join(names)
        + "\n"
    )
    gsv = p / "reads.gsv.gz"
    with gzip.open(gsv, "wt") as stream:
        for name in names:
            stream.write(
                f"parent\t500\t500\t{name}\t60\t+\tSVTYPE=INS;SVLEN=100;qoff_l=100;qoff_r=200\n"
            )
    return vcf, bam, gsv


@pytest.mark.parametrize(
    "names,q,expected",
    [
        (["a", "b", "c"], [20, 60, 254], True),
        (["a", "b", "c"], [20, 60, 255], False),
        (["m/8/ccs", "m/8/0_200", "c"], [60] * 3, False),
    ],
)
def test_locus_counts_molecules(tmp_path, names, q, expected):
    filter_locus(
        *inputs(tmp_path, names, q), tmp_path / "out", tmp_path / "audit", flank=10
    )
    assert ("PASS_LOCUS_EVIDENCE" in (tmp_path / "audit").read_text()) == expected


@pytest.mark.parametrize("role", ["kid", "dad", "mom"])
def test_alias_cannot_supply_independent_depth(tmp_path, role):
    from tests.test_trio_review import make_inputs, replay

    source = tmp_path / "input"
    make_inputs(source)
    bam = source / f"{role}.bam"
    with pysam.AlignmentFile(bam) as src:
        hdr, rows = src.header, list(src)
    rows[0].query_name, rows[1].query_name = "movie/2/ccs", "movie/2/0_500"
    with pysam.AlignmentFile(bam, "wb", header=hdr) as dest:
        for row in rows:
            dest.write(row)
    pysam.index(str(bam))
    result = replay(source, tmp_path / "review")
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert "NONINDEPENDENT_MOLECULES" in result["audit_flags"]


@pytest.mark.parametrize("empty", ["forward", "reverse"])
def test_a_zero_count_is_not_a_strand(tmp_path, empty):
    from minisv.trio_review import assign_tiers
    from tests.test_trio_review import make_inputs, replay

    source = tmp_path / "input"
    make_inputs(source)
    result = replay(source, tmp_path / "review")
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    result["flank_recheck"]["C"]["strands"][empty] = 0
    assert assign_tiers([result])[0]["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize("q", [0, 60, 255])
@pytest.mark.parametrize("alias_first", [True, False])
def test_unlisted_alias_does_not_disappear_at_mapq_filter(tmp_path, q, alias_first):
    names, qualities = ["movie/2/ccs", "movie/2/0_500"], [60, q]
    if alias_first:
        names.reverse()
        qualities.reverse()
    vcf, bam, gsv = inputs(tmp_path, names + ["b", "c"], qualities + [60, 60])
    vcf.write_text(vcf.read_text().replace("movie/2/0_500,", ""))
    audit = tmp_path / "audit"
    filter_locus(vcf, bam, gsv, tmp_path / "out", audit, flank=10)
    assert "PASS_LOCUS_EVIDENCE" not in audit.read_text()


@pytest.mark.parametrize(
    "problem", ["interior_clip", "overrun", "legal_clip", "only_skip"]
)
def test_alignment_boundary(tmp_path, problem):
    from minisv.trio_locus import query_interval

    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 500}]})
    r = pysam.AlignedSegment(header)
    r.reference_id = r.reference_start = 0
    r.cigarstring = {
        "interior_clip": "200M1S299M",
        "overrun": "501M",
        "legal_clip": "1S500M1S",
        "only_skip": "300D100I200D",
    }[problem]
    r.query_sequence = "C" * r.infer_query_length()
    interval = query_interval(r, 150, 250, 0)
    assert interval == ((151, 251) if problem == "legal_clip" else None)


@pytest.mark.parametrize("kind", ["INS", "DEL"])
@pytest.mark.parametrize("role", list("CFM"))
def test_c3_review_rechecks_independence_on_precomputed_inputs(tmp_path, kind, role):
    from minisv.trio_c3_only import review_deletion
    from minisv.trio_insertion import review_insertion
    from tests.test_trio_c3_only import calls, fixture, rewrite_reads
    from tests.test_trio_insertion import fixture as insertion

    if kind == "DEL":
        job = (calls(), *fixture(tmp_path), 0.08, "family")
        review = review_deletion
    else:
        job = insertion(tmp_path, length=50)
        review = review_insertion
    assert review(job)["tier"] == "HIGH_CONFIDENCE_CANDIDATE"

    def alias(i, r):
        if i < 2:
            r.query_name = ("movie/9/ccs", "movie/9/0_500")[i]

    rewrite_reads(job[2], role, tmp_path, alias)
    result = review(job)
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert "NONINDEPENDENT_MOLECULES" in result["audit_flags"]


@pytest.mark.parametrize(
    "problem", ["alias", "wrong_sum", "boolean", "negative", "unknown_key"]
)
def test_tier_rejects_inconsistent_support(tmp_path, problem):
    from minisv.trio_review import assign_tiers
    from tests.test_trio_review import make_inputs, replay

    source = tmp_path / "input"
    make_inputs(source)
    event = replay(source, tmp_path / "out")
    child = event["flank_recheck"]["C"]
    if problem == "alias":
        child["specific_names"][:2] = ["movie/9/ccs", "movie/9/0_100"]
    else:
        count = child["specific"]
        child["strands"] = {
            "boolean": {"forward": True, "reverse": count - 1},
            "negative": {"forward": -1, "reverse": count + 1},
            "wrong_sum": {"forward": count, "reverse": 1},
            "unknown_key": {"forward": 1, "reverse": count - 1, "?": 1},
        }[problem]
    assert assign_tiers([event])[0]["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize(
    "bad", ["SVLEN=.", "SVLEN=100,-80", "SVLEN=0", "SVLEN=2;SVLEN=100", "END=200"]
)
def test_c3_bad_value_preserves_both_outputs(tmp_path, bad):
    data = inputs(tmp_path, ["a", "b", "c"], [60] * 3)
    vcf = data[0]
    good = vcf.read_text()
    invalid = (
        good.splitlines()[-1].replace("\tid\t", "\tbad2\t").replace("SVLEN=100", bad)
    )
    vcf.write_text(good + invalid + "\n")
    out, audit = tmp_path / "out", tmp_path / "audit"
    for path in (out, audit):
        path.write_text("previous")
    with pytest.raises(ValueError, match="candidate.vcf.*bad2"):
        filter_locus(*data, out, audit, flank=10)
    assert out.read_text() == audit.read_text() == "previous"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("fault", ["missing", "duplicate"])
def test_unreadable_parent_is_not_negative_evidence(tmp_path, role, fault):
    from minisv.trio_insertion import review_insertion
    from tests.test_trio_insertion import fixture

    job = fixture(tmp_path, length=50)
    bam = job[2][role]
    with pysam.AlignmentFile(bam) as src:
        header, reads = src.header, list(src)
    with pysam.AlignmentFile(bam, "wb", header=header) as dst:
        for r in reads:
            dst.write(r)
        if fault == "missing":
            reads[0].query_name = "unreadable"
            reads[0].query_sequence = None
        dst.write(reads[0])
    pysam.index(bam)
    event = review_insertion(job)
    check = event["parent_placement_check"][role]
    assert check["status"] == "INCONCLUSIVE"
    assert reads[0].query_name in check["unresolved_names"]
    assert event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
