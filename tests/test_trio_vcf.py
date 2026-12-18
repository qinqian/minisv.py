import pytest

from minisv.trio_vcf import decode_info_value, encode_info_value, read_names


def test_encoded_names_round_trip_and_legacy_names_are_preserved():
    names = {"read,one", "read%2Ctwo", "read;three", "ordinary/read"}
    info = dict(
        RNAMES=",".join(encode_info_value(name) for name in sorted(names)),
        TRID=encode_info_value("repeat;with,delimiters"),
        MINISV_INFO_ENCODING="percent",
    )
    assert read_names(info) == names
    assert decode_info_value(info, "TRID") == "repeat;with,delimiters"
    assert read_names(dict(RNAMES="read%2Ctwo,ordinary/read")) == {
        "read%2Ctwo",
        "ordinary/read",
    }


@pytest.mark.parametrize("value", [".", "", "a,a", "a,b"])
def test_unique_legacy_name_counts(value):
    assert (
        len(read_names(dict(RNAMES=value)))
        == {"": 0, ".": 0, "a,a": 1, "a,b": 2}[value]
    )
