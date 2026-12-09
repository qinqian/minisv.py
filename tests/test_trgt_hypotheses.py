import pytest

from minisv.trio_alleles import allele_hypotheses


def test_unknown_origin_keeps_parent_hypotheses_and_30_boundary():
    row = dict(
        denovo_status="Y:?",
        index="0",
        child_AL="130",
        allele_origin="?",
        father_AL="100,101",
        mother_AL="100,130",
    )
    result = allele_hypotheses(row, minimum=30)
    assert [(r["parent"], r["delta"]) for r in result] == [("F", 30), ("M", 30)]
    assert allele_hypotheses(row) == []


def test_parent_delta_not_mean_difference():
    row = dict(
        denovo_status="Y:+",
        index="0",
        child_AL="771,1885",
        father_AL="699,1723",
        mother_AL="1885,3057",
        allele_origin="F:1",
        mean_diff_father="49",
    )
    result = allele_hypotheses(row)
    assert [(h["parent"], h["parent_index"], h["delta"]) for h in result] == [
        ("F", 1, 72)
    ]
    assert result[0]["origin_resolved"]


@pytest.mark.parametrize(
    "origin,parents", [("F:?", {"F"}), ("M:?", {"M"}), ("?", {"F", "M"})]
)
def test_partially_unknown_origin_keeps_compatible_parents(origin, parents):
    row = dict(
        denovo_status="Y:?",
        index="0",
        child_AL="200",
        father_AL="100,110",
        mother_AL="120,130",
        allele_origin=origin,
    )
    result = allele_hypotheses(row)
    assert {h["parent"] for h in result} == parents
    assert all(not h["origin_resolved"] for h in result)


@pytest.mark.parametrize(
    "field,value", [("allele_origin", "F:3"), ("index", "-1"), ("index", "2")]
)
def test_invalid_indices_identify_locus(field, value):
    row = dict(
        trid="locus-7",
        denovo_status="Y:+",
        index="0",
        child_AL="200",
        father_AL="100,110",
        mother_AL="120,130",
        allele_origin="F:1",
    )
    row[field] = value
    with pytest.raises(ValueError, match="locus-7"):
        allele_hypotheses(row)
