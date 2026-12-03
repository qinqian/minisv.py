"""Issue #4 regression tests for the genvcf export of merged MSV records."""

import pytest
from click.testing import CliRunner

from minisv.cli import cli


# Complete MSV rows supplied by Yoonsung1203, with columns delimited by tabs.
# https://github.com/qinqian/minisv.py/issues/4#issuecomment-7125994091
REPORTER_DEL10 = (
    "chr12\t17960941\t17961125\t.\t46\t+\t"
    "avg_mapq=60;count=Tumor:23,23;rt_len=18;SVTYPE=DEL;SVLEN=-184;"
    "qoff_l=18070;qoff_r=18090;tsd_len=20;polyA_len=-18;cen_dist=16754978;"
    "tsd_seq=tttttttttttttttttttt;"
    "insert=ttttttttttttttttttgagagagagtcttgctctgtcgcccaggctggagtgcagtggtgtg"
    "atctctgctcactgcaacctccgcctgccgggttcaagcgattctcctgcctcagcctccagag"
    "cagctgggactacaggggcacgccgccacgcccagc;"
)
REPORTER_DEL14 = (
    "chr16\t6601975\t>>\tchr16\t6818703\t.\t8\t+\t"
    "avg_mapq=60;count=Tumor:3,5;rt_len=0;SVTYPE=DEL;SVLEN=-216735;"
    "sv_region=6601969,6818710;tsd_len=6;qoff_l=20759;qoff_r=20765;qgap=-6;"
    "mapq=60,60;aln_len=20765,11921;cen_dist=29418120;cen_overlap=0"
)


def genvcf(*records):
    result = CliRunner().invoke(
        cli, ["genvcf", "-"], input="\n".join(records) + "\n", catch_exceptions=False
    )
    assert result.exit_code == 0, result.output
    return [
        line.split("\t") for line in result.output.splitlines() if not line.startswith("#")
    ]


def info_fields(text):
    return dict(field.split("=", 1) for field in text.split(";") if field)


def test_reporter_del10_anchor_and_deleted_sequence():
    (record,) = genvcf(REPORTER_DEL10)
    assert record[:7] == ["chr12", "17960941", "del_1", "N", "<DEL>", "46", "PASS"]
    info = info_fields(record[7])
    source = info_fields(REPORTER_DEL10.split("\t")[-1])
    assert (info["END"], info["SVLEN"]) == ("17961125", "-184")
    assert info["SEQ"] == source["tsd_seq"] + source["insert"]
    assert len(info["SEQ"]) == 184


def test_reporter_del14_preserves_split_read_coordinates_and_stored_length():
    (record,) = genvcf(REPORTER_DEL14)
    assert record[:7] == ["chr16", "6601976", "del_1", "N", "<DEL>", "8", "PASS"]
    # This historical MSV already contains the upstream query-overlap estimate.
    assert info_fields(record[7]) == {
        "SVTYPE": "DEL",
        "END": "6818703",
        "SVLEN": "-216735",
    }


@pytest.mark.parametrize(
    ("start", "end", "strand"),
    [
        pytest.param(120, 121, "+", id="one-base-deletion"),
        pytest.param(0, 50, "+", id="virtual-anchor-before-first-base"),
        pytest.param(1, 51, "+", id="first-base-is-anchor"),
        pytest.param(700, 775, "-", id="reverse-strand"),
    ],
)
def test_cigar_deletion_uses_base_before_half_open_interval(start, end, strand):
    length = end - start
    (record,) = genvcf(
        f"chr1\t{start}\t{end}\t.\t3\t{strand}\tSVTYPE=DEL;SVLEN=-{length}"
    )
    assert record[4] == "<DEL>"
    assert int(record[1]) == start
    info = info_fields(record[7])
    assert (int(info["END"]), int(info["SVLEN"])) == (end, -length)


def test_equivalent_50bp_cigar_and_split_deletions_export_the_same_span():
    # Both MSV inputs specify a 50 bp deletion. Their first coordinates use different bases.
    records = genvcf(
        "chr1\t200\t250\t.\t3\t+\tSVTYPE=DEL;SVLEN=-50",
        "chr1\t199\t>>\tchr1\t250\t.\t3\t+\tSVTYPE=DEL;SVLEN=-50;qgap=0",
    )
    assert len(records) == 2
    for record in records:
        assert (record[1], record[4]) == ("200", "<DEL>")
        assert info_fields(record[7]) == {"SVTYPE": "DEL", "END": "250", "SVLEN": "-50"}


@pytest.mark.parametrize(
    ("msv", "expected_alt"),
    [
        ("chr1\t100\t100\t.\t3\t+\tSVTYPE=INS;SVLEN=50", "<INS>"),
        ("chr1\t100\t<<\tchr1\t300\t.\t3\t-\tSVTYPE=DUP;SVLEN=200", "<DUP>"),
        ("chr1\t100\t><\tchr1\t300\t.\t3\t+\tSVTYPE=INV;SVLEN=200", "<INV>"),
    ],
    ids=["cigar-insertion", "split-duplication", "split-inversion"],
)
def test_other_symbolic_events_preserve_their_positions(msv, expected_alt):
    (record,) = genvcf(msv)
    assert (record[1], record[4]) == ("101", expected_alt)


def test_breakend_pair_preserves_both_mate_positions():
    left, right = genvcf("chr1\t100\t>>\tchr2\t300\t.\t3\t+\tSVTYPE=BND")
    assert (left[0], left[1], left[4]) == ("chr1", "101", "N[chr2:301[")
    assert (right[0], right[1], right[4]) == ("chr2", "301", "]chr1:101]N")
    assert info_fields(left[7])["MATEID"] == right[2]
    assert info_fields(right[7])["MATEID"] == left[2]
