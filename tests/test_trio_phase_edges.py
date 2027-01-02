"""Adversarial indexed BAM fixtures for optional phase transfer."""
import json
from copy import deepcopy

import pysam
import pytest

from minisv.trio_parent_phase import prepare_phase
from minisv.trio_pipeline import run
from tests.test_trio_parent_phase import family


def rewrite(path, change):
    with pysam.AlignmentFile(path) as src:
        header, reads = src.header, list(src)
    change(reads, header)
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for r in reads:
            out.write(r)


@pytest.mark.parametrize(
    "phase_sets",
    [
        pytest.param([2**31 - 1] * 12, id="int32-max"),
        pytest.param([2**31] * 12, id="uint32-high-bit"),
        pytest.param([2**32 - 1] * 12, id="uint32-max"),
        pytest.param([100] * 2 + [2**31] * 10, id="mixed"),
    ],
)
def test_unsigned_phase_set_transfer(tmp_path, phase_sets):
    manifest, donor, _ = family(tmp_path)

    def change(rows, header):
        for read, ps in zip(rows, phase_sets, strict=True):
            read.set_tag("PS", ps, value_type="I")

    rewrite(donor, change)
    pysam.index(str(donor))

    def pairs(path):
        with pysam.AlignmentFile(path, require_index=True) as bam:
            return [
                (r.query_name, r.get_tag("HP"), r.get_tag("PS"))
                for r in bam.fetch("chr1")
            ]

    expected = pairs(donor)
    assert [ps for _, _, ps in expected] == phase_sets
    out = tmp_path / "phase"
    report = prepare_phase(manifest, out, donor)
    assert report["parents"]["father"]["counts"]["tagged"] == len(expected)
    assert pairs(out / "father.bam") == expected

    config = json.loads(manifest.read_text())
    config["father"]["bam"] = str(donor)
    direct_manifest = tmp_path / "direct.json"
    direct_manifest.write_text(json.dumps(config))
    direct = run(direct_manifest, tmp_path / "direct", workers=1, recompute_local=True)
    copied = run(out / "family.json", tmp_path / "copied", workers=1)
    assert direct["origin_promotions"] == copied["origin_promotions"] == 1
    assert direct["tiers"] == copied["tiers"] == {"HIGH_CONFIDENCE_CANDIDATE": 1}


@pytest.mark.parametrize(
    "kind",
    [
        "rg_twice",
        "rg_wrong_type",
        "hp_float",
        "ps_twice",
        "hard_clip",
        "internal_soft_clip",
        "overrun",
        "unknown_name",
    ],
)
def test_malformed_phase_records(tmp_path, kind):
    manifest, donor, original = family(tmp_path)

    def change(rows, header):
        r = rows[0]
        if kind == "rg_twice":
            group = header.to_dict()["RG"][0]["ID"]
            r.set_tag("RG", group)
            r.set_tag("RG", "unrelated", replace=False)
        if kind == "rg_wrong_type":
            r.set_tag("RG", header.to_dict()["RG"][0]["ID"], "H")
        if kind == "hard_clip":
            r.cigarstring = "2H1000M"
        if kind == "internal_soft_clip":
            r.cigarstring = "400M1S199M1D400M"
        if kind == "overrun":
            r.cigarstring = "500M1D500M"
        if kind == "hp_float":
            r.set_tag("HP", 1.0, "f")
        if kind == "ps_twice":
            r.set_tag("PS", 100, replace=False)
        if kind == "unknown_name":
            r.query_name = "*"

    rewrite(donor, change)
    if kind in ("unknown_name", "overrun"):
        rewrite(original, change)
        pysam.index(str(original))
    report = prepare_phase(manifest, tmp_path / "out", donor)
    assert report["parents"]["father"]["counts"]["tagged"] == 11
    with pysam.AlignmentFile(tmp_path / "out/father.bam", require_index=True) as bam:
        first = next(bam)
        assert not first.has_tag("HP") and not first.has_tag("PS")


@pytest.mark.parametrize("order", [0, 1])
@pytest.mark.parametrize("kind", ["same", "alias"])
def test_duplicate_target_with_one_ineligible_primary(tmp_path, order, kind):
    manifest, donor, original = family(tmp_path)

    def change(rows, header):
        rows[0].query_name = "movie/8/ccs"

    rewrite(donor, change)

    def duplicate(rows, header):
        change(rows, header)
        extra = deepcopy(rows[0])
        if kind == "alias":
            extra.query_name = "movie/8/0_1000"
        extra.mapping_quality = 0
        rows.insert(order, extra)

    rewrite(original, duplicate)
    pysam.index(str(original))
    before = original.read_bytes()
    with pytest.raises(ValueError, match="Duplicate target"):
        prepare_phase(manifest, tmp_path / "out", donor)
    assert original.read_bytes() == before
    assert not (tmp_path / "out").exists()
    assert not list(tmp_path.glob(".minisv-phase-*"))


@pytest.mark.parametrize("cigar", ["400M1I199M1D400M", "1S499M1D500M", "500M1D499M1S"])
def test_refined_cigar_allowed_when_span_preserved(tmp_path, cigar):
    manifest, donor, original = family(tmp_path)

    def change(rows, header):
        rows[0].cigarstring = cigar

    rewrite(donor, change)
    prepare_phase(manifest, tmp_path / "out", donor)
    with pysam.AlignmentFile(tmp_path / "out" / "father.bam") as bam:
        r = next(bam)
        assert r.has_tag("HP") and r.cigarstring == "1000M"
    assert json.loads(manifest.read_text())["father"]["bam"] == str(original)
