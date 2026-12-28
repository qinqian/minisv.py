import json
import shutil

import pysam
import pytest

from minisv.trio_parent_topology import endpoint_match, segment
from minisv.trio_structural import rc, review_structural
from minisv.trio_structural_confidence import assess, duplication_dosage
from tests.test_trio_structural import fixture


def phased_split_fixture(tmp_path, typ="INV", missing_hp=False, bad_sa=False):
    event, ref, members, _ = fixture(tmp_path, typ)
    if typ == "BND":
        event["audit_flags"] = []
        event["records"] = [
            dict(
                id="a",
                source="x",
                original_record="chr1\t1000\ta\tN\tN[chr2:2000[\t.\tPASS\tSVTYPE=BND;MATEID=b",
            ),
            dict(
                id="b",
                source="x",
                original_record="chr2\t2000\tb\tN\t]chr1:1000]N\t.\tPASS\tSVTYPE=BND;MATEID=a",
            ),
        ]
    for role, m in members.items():
        raw = tmp_path / (role + ".new.bam")
        with pysam.AlignmentFile(m["bam"]) as src, pysam.AlignmentFile(
            raw, "wb", header=src.header
        ) as dst:
            for r in src:
                if role != "C" and not missing_hp:
                    r.set_tag("HP", 1 + int(r.query_name.split(".")[-1]) % 2)
                    r.set_tag("PS", 10)
                if role == "C" and ".alt." in r.query_name:
                    j, i = map(int, r.query_name.split(".")[-2:])
                    a, b = event["junctions"][j]
                    # Build reference-oriented alignments of the two physical read halves.
                    alt = r.query_sequence
                    a_reverse = (a[2] == "R") != bool(i % 2)
                    b_reverse = (b[2] == "L") != bool(i % 2)
                    physical = rc(alt) if i % 2 else alt
                    r.query_sequence = rc(physical) if a_reverse else physical
                    r.flag = 16 if a_reverse else 0
                    r.reference_start = a[1] - 200 if a[2] == "L" else a[1]
                    r.cigarstring = "200M200S" if a[2] == "L" else "200S200M"
                    bpos = (b[1] - 200 if b[2] == "L" else b[1]) + 1
                    bcigar = "200M200S" if b[2] == "L" else "200S200M"
                    if not bad_sa:
                        r.set_tag(
                            "SA",
                            f'{b[0]},{bpos},{"-" if b_reverse else "+"},{bcigar},60,0;',
                        )
                dst.write(r)
        dest = tmp_path / (role + ".sorted.bam")
        pysam.sort("-o", str(dest), str(raw))
        pysam.index(str(dest))
        m["bam"] = str(dest)
    return event, ref, {r: m["bam"] for r, m in members.items()}


@pytest.mark.parametrize("typ", ["INV", "BND"])
def test_strict_positive_requires_sequence_topology_and_phased_parents(tmp_path, typ):
    event, ref, bams = phased_split_fixture(tmp_path, typ)
    result = review_structural((event, ref, bams, 0.08, "strict_v1"))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE", result["audit_flags"]
    assert result["structural_confidence"]["eligible_high_confidence"]
    audited = assess(result, bams, "audit")
    assert audited["tier"] == "REVIEW_REQUIRED"


@pytest.mark.parametrize(
    "kw,flag",
    [
        ({"missing_hp": True}, "PARENT_PHASED_CALLABILITY_UNRESOLVED"),
        ({"bad_sa": True}, "CHILD_SPLIT_TOPOLOGY_UNRESOLVED"),
    ],
)
def test_missing_orthogonal_evidence_prevents_promotion(tmp_path, kw, flag):
    event, ref, bams = phased_split_fixture(tmp_path, **kw)
    result = review_structural((event, ref, bams, 0.08, "strict_v1"))
    assert flag in result["audit_flags"]
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


def test_existing_parent_conflict_cannot_be_cleared(tmp_path):
    event, ref, bams = phased_split_fixture(tmp_path)
    event["audit_flags"].append("PARENT_TARGET_JUNCTION")
    result = review_structural((event, ref, bams, 0.08, "strict_v1"))
    assert "PARENT_TARGET_JUNCTION" in result["audit_flags"]
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


def test_split_cigar_hard_clips_and_orientation():
    s = segment("chr1", 800, "-", "200M200H", 60)
    assert endpoint_match(s, ("chr1", 1000, "L")) == (200, False)
    assert s["length"] == 400
    assert segment("chr1", 800, "+", "90M310S", 60) is None
    assert segment("chr1", 800, "+", "200M200S", 10) is None


@pytest.mark.parametrize(
    "extra_child,extra_parent,passed", [(10, 0, True), (0, 0, False), (10, 10, False)]
)
def test_duplication_dosage_from_aligned_bases(
    tmp_path, extra_child, extra_parent, passed
):
    bams = {}
    for role in ("C", "F", "M"):
        raw = tmp_path / (role + ".bam")
        with pysam.AlignmentFile(
            raw, "wb", header={"SQ": [{"SN": "chr1", "LN": 10000}]}
        ) as out:
            for i in range(20):
                r = pysam.AlignedSegment()
                r.query_name = f"b{i}"
                r.query_sequence = "A" * 10000
                r.reference_id = 0
                r.reference_start = 0
                r.mapping_quality = 60
                r.cigarstring = "10000M"
                out.write(r)
            for i in range(extra_child if role == "C" else extra_parent):
                r = pysam.AlignedSegment()
                r.query_name = f"e{i}"
                r.query_sequence = "A" * 2000
                r.reference_id = 0
                r.reference_start = 3000
                r.mapping_quality = 60
                r.cigarstring = "2000M"
                out.write(r)
        pysam.index(str(raw))
        bams[role] = str(raw)
    result = duplication_dosage(
        dict(junctions=[(("chr1", 3000, "R"), ("chr1", 5000, "L"))]), bams
    )
    assert result["passed"] == passed
    assert result["samples"]["C"]["ratio"] == (20 + extra_child) / 20


def test_tandem_duplication_full_strict_path(tmp_path):
    import random

    from minisv.trio_structural import models, structural_events

    rng = random.Random(12)
    sequence = "".join(rng.choices("ACGT", k=10000))
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + sequence + "\n")
    pysam.faidx(str(ref))
    line = "chr1\t3000\tdup\tN\t<DUP>\t60\tPASS\tSVTYPE=DUP;END=5000"
    events, _ = structural_events(
        [dict(sample="kid", id="dup", original_record=line)], "dad__mom"
    )
    event = events[0]
    pair = event["junctions"][0]
    with pysam.FastaFile(ref) as fa:
        alt, _ = models(fa, pair)
    bams = {}
    for role in ("C", "F", "M"):
        raw = tmp_path / (role + ".raw.bam")
        with pysam.AlignmentFile(
            raw, "wb", header={"SQ": [{"SN": "chr1", "LN": 10000}]}
        ) as out:
            for i in range(20):
                r = pysam.AlignedSegment()
                r.query_name = f"{role}.ref{i}"
                r.query_sequence = sequence
                r.reference_id = 0
                r.reference_start = 0
                r.cigarstring = "10000M"
                r.mapping_quality = 60
                r.set_tag("HP", 1 + i % 2)
                r.set_tag("PS", 10)
                out.write(r)
            if role == "C":
                for i in range(10):
                    r = pysam.AlignedSegment()
                    r.query_name = f"extra{i}"
                    r.query_sequence = sequence[3000:5000]
                    r.reference_id = 0
                    r.reference_start = 3000
                    r.cigarstring = "2000M"
                    r.mapping_quality = 60
                    out.write(r)
                for i in range(4):
                    r = pysam.AlignedSegment()
                    r.query_name = f"alt{i}"
                    r.query_sequence = rc(alt)
                    r.reference_id = 0
                    r.reference_start = 3000
                    r.cigarstring = "200S200M"
                    r.mapping_quality = 60
                    r.flag = 16 if i % 2 == 0 else 0
                    r.set_tag(
                        "SA", f'chr1,4801,{"-" if i%2==0 else "+"},200M200S,60,0;'
                    )
                    out.write(r)
        dest = tmp_path / (role + ".bam")
        pysam.sort("-o", str(dest), str(raw))
        pysam.index(str(dest))
        bams[role] = str(dest)
    result = review_structural((event, str(ref), bams, 0.08, "strict_v1"))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE", result["audit_flags"]
    assert result["structural_confidence"]["dosage"]["passed"]


@pytest.mark.parametrize("cigar", ["100Mjunk", "100M0S", "100M10S100M", None])
def test_invalid_cigar_is_not_split_support(cigar):
    assert segment("chr1", 100, "+", cigar, 60) is None


def test_malformed_sa_does_not_destroy_valid_entries():
    from minisv.trio_parent_topology import supplementary_segments

    tag = "chr1,x,+,200M,60,0;chr1,10,+,200M,bad,0;chr1,10,+,200M,60,0;"
    assert list(supplementary_segments(tag)) == [("chr1", 9, "+", "200M", 60)]


def test_repeated_junction_cannot_complete_an_inversion(tmp_path):
    event, ref, bams = phased_split_fixture(tmp_path)
    result = review_structural((event, ref, bams, 0.08, "strict_v1"))
    result["junction_evidence"] = [result["junction_evidence"][0]] * 2
    checked = assess(result, bams, "strict_v1")
    assert "INCOMPLETE_JUNCTION_REVIEW" in checked["audit_flags"]
    assert checked["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize(
    "cigar,expected",
    [
        ("400M", True),
        ("199=1X200=", True),
        ("199M1X200=", True),
        ("200=1I200=", False),
        ("200=1D200=", False),
        ("200M1N200M", False),
        ("199=1X199=", False),
    ],
)
def test_reference_callability_ignores_cigar_substitution_encoding(cigar, expected):
    from minisv.trio_structural_confidence import spans_context

    read = pysam.AlignedSegment()
    read.reference_start = 300
    read.cigarstring = cigar
    assert spans_context(read, 300, 700) == expected


def test_conflicting_hp_cannot_count_twice(tmp_path):
    from minisv.trio_structural_confidence import parent_haplotypes

    bam = tmp_path / "ambiguous.bam"
    names = ["a", "b", "c"]
    with pysam.AlignmentFile(
        bam, "wb", header={"SQ": [dict(SN="chr1", LN=1000)]}
    ) as out:
        for name in names:
            for hp in [1, 2]:
                read = pysam.AlignedSegment()
                read.query_name = name
                read.reference_id = 0
                read.reference_start = 0
                read.query_sequence = "A" * 900
                read.cigarstring = "900M"
                read.mapping_quality = 60
                read.set_tag("HP", hp)
                read.set_tag("PS", 1)
                out.write(read)
    pysam.index(str(bam))
    assert not parent_haplotypes(bam, ("chr1", 500, "L"), names)["passed"]


@pytest.mark.parametrize(
    "policy,sibling,tier",
    [
        ("audit", False, "REVIEW_REQUIRED"),
        ("strict_v1", False, "HIGH_CONFIDENCE_CANDIDATE"),
        ("strict_v1", True, "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"),
    ],
)
def test_integrated_policy_and_sibling_veto(tmp_path, policy, sibling, tier):
    from minisv.trio_pipeline import run

    event, ref, bams = phased_split_fixture(tmp_path)
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(event["records"][0]["original_record"] + "\n")
    children = [dict(sample="kid", bam=bams["C"], candidate_vcf=str(vcf))]
    if sibling:
        bam = str(tmp_path / "sib.bam")
        for suffix in ("", ".bai"):
            shutil.copyfile(bams["C"] + suffix, bam + suffix)
        children.append(dict(sample="sib", bam=bam, candidate_vcf=str(vcf)))
    config = dict(
        reference=ref,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
        children=children,
    )
    if policy != "audit":
        config["structural_confidence_policy"] = policy
    manifest = tmp_path / "family.json"
    manifest.write_text(json.dumps(config))
    out = tmp_path / "out"
    summary = run(manifest, out, workers=1)
    assert summary["tiers"] == {tier: len(children)}
    assert summary["structural_confidence_policy"] == policy
    assert summary["parent_topology_classes"] == {
        "NO_PARENT_TARGET_SEQUENCE_OBSERVED": len(children)
    }
    rows = list(map(json.loads, (out / "all_reviewed.jsonl").read_text().splitlines()))
    assert len(rows) == len(children)
    for row in rows:
        assert ("JUNCTION_SHARED_WITH_SIBLING" in row["audit_flags"]) == sibling
        assert row["structural_confidence"]["eligible_high_confidence"] == (not sibling)
    assert bool((out / "high_confidence_candidates.jsonl").read_text()) == (
        tier == "HIGH_CONFIDENCE_CANDIDATE"
    )


@pytest.mark.parametrize(
    "mode", ["distant_repeat", "invalid_ps", "unknown_mapq", "same_molecule"]
)
def test_false_independence_blocks_strict_eligibility(tmp_path, mode):
    event, ref, bams = phased_split_fixture(tmp_path)
    role = "F" if mode == "invalid_ps" else "C"
    path = tmp_path / "modified.bam"
    with pysam.AlignmentFile(bams[role]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for r in src:
            if mode == "invalid_ps":
                r.set_tag("PS", "10")
            elif ".alt.0." in r.query_name:
                if mode == "unknown_mapq":
                    r.mapping_quality = 255
                elif mode == "same_molecule":
                    r.query_name = (
                        "movie/1/"
                        + str(int(r.query_name.split(".")[-1]) * 400)
                        + "_2000"
                    )
                else:
                    # Keep the same endpoint geometry and full molecule length
                    # in BAM and SA, but place the motif 600 bp past the split.
                    r.query_sequence = "A" * 600 + r.query_sequence
                    r.cigarstring = "200M800S"
                    r.set_tag("SA", r.get_tag("SA").replace("200M200S", "600S200M200S"))
            dst.write(r)
    pysam.index(str(path))
    bams[role] = str(path)
    result = review_structural((event, ref, bams, 0.08, "strict_v1"))
    assert not result["structural_confidence"]["eligible_high_confidence"]
    if mode == "distant_repeat":
        assert result["junction_support_reproduced"]
        assert not result["structural_confidence"]["junctions"][0]["split_names"]
    elif mode == "invalid_ps":
        assert "PARENT_PHASED_CALLABILITY_UNRESOLVED" in result["audit_flags"]
    elif mode == "same_molecule":
        assert "UNRESOLVED_JUNCTION_READ" in result["audit_flags"]
    else:
        assert "CHILD_JUNCTION_NOT_REPRODUCED" in result["audit_flags"]
