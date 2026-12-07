"""Controlled replays of the two merged deletion records posted in issue #4."""

from minisv.breakpoint import break_end_coord, infer_svtype
from minisv.cli import opt

from .test_issue4_deletion_export import REPORTER_DEL10, REPORTER_DEL14, genvcf, info_fields


def test_del10_clearing_tsd_annotation_preserves_coordinates_and_deleted_sequence():
    columns, info = REPORTER_DEL10.rsplit("\t", 1)
    source = info_fields(info)
    assert source["tsd_seq"] == "t" * 20
    deleted_sequence = source["tsd_seq"] + source["insert"]

    # Move the T tract into the sequence field so both records describe the same allele.
    neutral = {**source, "tsd_len": "0", "tsd_seq": ".", "insert": deleted_sequence}
    neutral_info = ";".join(f"{key}={value}" for key, value in neutral.items())
    posted, control = genvcf(REPORTER_DEL10, f"{columns}\t{neutral_info}")
    posted_info, control_info = info_fields(posted[7]), info_fields(control[7])

    assert posted[1] == control[1]
    assert posted_info["END"] == control_info["END"] == "17961125"
    assert posted_info["SVLEN"] == control_info["SVLEN"] == "-184"
    assert posted_info["SEQ"] == control_info["SEQ"] == deleted_sequence


def test_del14_removing_only_query_overlap_reduces_length_estimate_by_six_bases():
    fields = REPORTER_DEL14.split("\t")
    source = info_fields(fields[-1])
    query_gap = int(source["qgap"])
    overlap = int(source["qoff_r"]) - int(source["qoff_l"])
    assert -query_gap == overlap == int(source["tsd_len"]) == 6

    orientation = fields[2]
    left_length, right_length = map(int, source["aln_len"].split(","))
    left = break_end_coord(fields[0], orientation[0], int(fields[1]), left_length)
    right = break_end_coord(fields[3], orientation[1], int(fields[4]), right_length)
    options = opt(cen={}, min_len=50)
    posted = info_fields(infer_svtype(options, left, right, orientation, query_gap).str)
    control = info_fields(infer_svtype(options, left, right, orientation, 0).str)

    assert posted["SVTYPE"] == control["SVTYPE"] == "DEL"
    assert int(posted["tsd_len"]) == overlap
    assert int(control["tsd_len"]) == 0
    assert int(control["SVLEN"]) - int(posted["SVLEN"]) == overlap
