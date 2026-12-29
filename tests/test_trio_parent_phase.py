"""End-to-end checks for transfer of existing parent phase observations."""

import json
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from minisv.denovo_cli import cli
from minisv.trio_parent_phase import prepare_phase
from minisv.trio_pipeline import run
from tests.test_trio_origin_review import fixture


def family(root, parent="dad", minor=6):
    cache, ref = fixture(root)
    path = ref.parent / (parent + ".bam")
    phased = root / "source.bam"
    with pysam.AlignmentFile(path) as src:
        header, reads = src.header, list(src)
    with pysam.AlignmentFile(phased, "wb", header=header) as dest:
        for i, r in enumerate(reads):
            r.set_tag("HP", 2 if i < minor else 1)
            dest.write(r)
    with pysam.AlignmentFile(path, "wb", header=header) as dest:
        for r in reads:
            r.set_tag("HP", None)
            r.set_tag("PS", None)
            dest.write(r)
    pysam.index(str(path))
    vcf = root / "events.vcf"
    empty = root / "c3.vcf"
    head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    empty.write_text(head)
    vcf.write_text(
        head + "chr1\t301\tins\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=50;"
        "TRID=chr1_300_400_demo;RNAMES=kid_0,kid_1,kid_2\n"
    )

    def member(sample):
        return dict(sample=sample, bam=str(ref.parent / (sample + ".bam")))

    manifest = root / "manifest.json"
    manifest.write_text(
        json.dumps(
            dict(
                reference=str(ref),
                father=member("dad"),
                mother=member("mom"),
                trgt_directory=str(ref.parent),
                children=[
                    dict(
                        member("kid"),
                        candidate_vcf=str(vcf),
                        c3_vcf=str(empty),
                        local_directory=str(cache.parent),
                    )
                ],
            )
        )
    )
    return manifest, phased, path


@pytest.mark.parametrize(
    "parent,option", [("dad", "--father-phased"), ("mom", "--mother-phased")]
)
@pytest.mark.parametrize("minor", [1, 2])
def test_family_recomputes_on_original_alignments(tmp_path, parent, option, minor):
    manifest, phased, original = family(tmp_path, parent, minor)
    before = json.loads(manifest.read_text())
    baseline = run(manifest, tmp_path / "baseline", workers=1, recompute_local=True)
    assert baseline["origin_promotions"] == 0
    out = tmp_path / "phase"
    result = CliRunner().invoke(
        cli, ["prepare-phase", "-m", str(manifest), option, str(phased), "-o", str(out)]
    )
    assert result.exit_code == 0, result.output
    role = "father" if parent == "dad" else "mother"
    new = json.loads((out / "family.json").read_text())
    assert json.loads(manifest.read_text()) == before
    assert new["children"][0]["bam"] == before["children"][0]["bam"]
    assert "local_directory" not in new["children"][0]
    with pysam.AlignmentFile(original) as src, pysam.AlignmentFile(
        new[role]["bam"], require_index=True
    ) as dest:
        for a, b in zip(src.fetch(), dest.fetch(), strict=True):
            assert not a.has_tag("HP") and b.get_tag("PS") == 100
            b.set_tag("HP", None)
            b.set_tag("PS", None)
            assert a.to_string() == b.to_string()
    calls = tmp_path / "calls"
    summary = run(out / "family.json", calls, workers=1)
    assert summary["origin_promotions"] == int(minor == 2)
    high = (calls / "high_confidence_candidates.jsonl").read_text()
    review = (calls / "review_required.jsonl").read_text()
    assert bool(high) == (minor == 2) and bool(review) == (minor == 1)
    row = json.loads(high or review)
    for counts in row["origin_review"]["parent_phase"][role[0].upper()].values():
        assert counts["100"] == {"1": 12 - minor, "2": minor}


def test_ambiguous_or_incompatible_reads_stay_untagged(tmp_path):
    manifest, phased, _ = family(tmp_path)
    with pysam.AlignmentFile(phased) as src:
        header, reads = src.header, list(src)
    reads[1].query_sequence = "C" * 1000
    reads[2].set_tag("HP", 3)
    reads[3].set_tag("PS", None)
    reads[4].set_tag("RG", "unknown")
    reads[5].mapping_quality = 255
    reads[6].flag = 256
    reads[7].flag = 16 if not reads[7].is_reverse else 0
    reads[8].cigarstring = "999M1S"
    reads[9].set_tag("HP", 1, replace=False)
    with pysam.AlignmentFile(phased, "wb", header=header) as out:
        out.write(reads[0])
        for r in reads:
            out.write(r)
    out = tmp_path / "phase"
    report = prepare_phase(manifest, out, phased)
    assert report["parents"]["father"]["counts"]["tagged"] == 2
    with pysam.AlignmentFile(out / "father.bam") as bam:
        assert [r.query_name for r in bam if r.has_tag("HP")] == ["dad_10", "dad_11"]


@pytest.mark.parametrize(
    "case",
    [
        "wrong_parent",
        "mixed_phase",
        "duplicate",
        "alias",
        "cache_only",
        "existing",
        "no_source",
    ],
)
def test_refuse_invalid_inputs_without_publishing(tmp_path, case):
    manifest, phased, original = family(tmp_path)
    data = json.loads(manifest.read_text())
    output = tmp_path / "new"
    if case == "wrong_parent":
        phased = Path(data["mother"]["bam"])
        copy = tmp_path / "wrong.bam"
        copy.write_bytes(phased.read_bytes())
        phased = copy
    if case == "mixed_phase":
        original.write_bytes(phased.read_bytes())
        pysam.index(str(original))
    if case == "duplicate":
        with pysam.AlignmentFile(original) as src:
            header, reads = src.header, list(src)
        with pysam.AlignmentFile(original, "wb", header=header) as dest:
            dest.write(reads[0])
            for r in reads:
                dest.write(r)
        pysam.index(str(original))
    if case == "alias":
        phased = tmp_path / "linked.bam"
        phased.hardlink_to(original)
    if case == "cache_only":
        del data["children"][0]["candidate_vcf"]
        manifest.write_text(json.dumps(data))
    if case == "existing":
        output = original
    if case == "no_source":
        phased = None
    old = original.read_bytes()
    with pytest.raises((OSError, ValueError)):
        prepare_phase(manifest, output, phased)
    assert original.read_bytes() == old
    assert not (tmp_path / "new").exists()
    assert not list(tmp_path.glob(".minisv-phase-*"))


def test_second_parent_failure_leaves_no_partial_family(tmp_path):
    manifest, phased, original = family(tmp_path)
    wrong = tmp_path / "not_mom.bam"
    wrong.write_bytes(phased.read_bytes())
    before = original.read_bytes()
    with pytest.raises(ValueError, match="read groups"):
        prepare_phase(manifest, tmp_path / "new", phased, wrong)
    assert original.read_bytes() == before
    assert not (tmp_path / "new").exists()
    assert not list(tmp_path.glob(".minisv-phase-*"))


@pytest.mark.parametrize("case", ["ps", "contig", "alias", "haploid"])
def test_reject_ambiguous_phase_evidence(tmp_path, case):
    manifest, phased, original = family(tmp_path, minor=2)
    with pysam.AlignmentFile(phased) as src:
        header, reads = src.header.to_dict(), list(src)
    if case == "contig":
        header["SQ"][0]["LN"] += 1
    if case == "ps":
        for r in reads:
            r.set_tag("PS", -1)
    if case == "alias":
        reads[0].query_name = "movie/42/ccs"
        reads[1].query_name = "movie/42/0_1000"
    if case == "haploid":
        for r in reads:
            r.set_tag("PS", r.get_tag("HP"))
    with pysam.AlignmentFile(phased, "wb", header=header) as dest:
        for r in reads:
            dest.write(r)
    out = tmp_path / "prepared"
    if case in ("contig", "ps"):
        with pytest.raises(ValueError, match="reference dictionaries|No compatible"):
            prepare_phase(manifest, out, phased)
        assert not out.exists()
        return
    if case == "alias":
        with pysam.AlignmentFile(original) as src:
            original_reads = list(src)
        with pysam.AlignmentFile(original, "wb", header=header) as dest:
            for r, donor in zip(original_reads, reads, strict=True):
                r.query_name = donor.query_name
                dest.write(r)
        pysam.index(str(original))
    report = prepare_phase(manifest, out, phased)
    if case == "alias":
        assert report["parents"]["father"]["counts"]["tagged"] == 10
    else:
        summary = run(out / "family.json", tmp_path / "review", workers=1)
        assert summary["origin_promotions"] == 0
        assert summary["tiers"] == {"REVIEW_REQUIRED": 1}
