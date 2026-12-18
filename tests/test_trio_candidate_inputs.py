import csv
import json
import os
from pathlib import Path

import pysam
import pytest

from minisv.trio_alleles import allele_hypotheses, build_candidates
from minisv.trio_prepare import prepare_candidates
from minisv.trio_vcf import read_names


def test_non_denovo_input_does_not_generate_hypotheses():
    assert allele_hypotheses({"denovo_status": "N"}) == []


def write_caller(path, length="60", names="a,b", extra="", alt="<INS>", position=500):
    path.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=10000>\n"
        '##ALT=<ID=INS,Description="Insertion">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr1\t{position}\tcaller-1\tN\t{alt}\t.\tPASS\tSVTYPE=INS;"
        + (f"SVLEN={length};" if length is not None else "")
        + f"RNAMES={names}{extra}\n"
    )


def trgt_inputs(tmp_path, names=("read1", "read2"), trid="chr1_200_250_test"):
    row = dict(
        chrom="chr1",
        start="200",
        end="250",
        trid=trid,
        denovo_status="Y:+",
        index="0",
        child_AL="130,70",
        father_AL="100,100",
        mother_AL="100,70",
        allele_origin="F:1",
    )
    signal = tmp_path / "signal.tsv"
    with signal.open("w") as out:
        writer = csv.DictWriter(out, fieldnames=list(row), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)
        writer.writerow(dict(row, index="1", allele_origin="M:1"))
    bam = tmp_path / "kid.spanning.sorted.bam"
    with pysam.AlignmentFile(
        bam,
        "wb",
        header={"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]},
    ) as out:
        # Duplicated alignments count once. AL=2 and another TR must be excluded.
        for name, allele, locus in [
            *((name, allele, trid) for allele in (0, 1) for name in names),
            (names[0], 0, trid),
            ("wrong-allele", 2, trid),
            ("wrong-locus", 0, "other"),
        ]:
            read = pysam.AlignedSegment()
            read.query_name = name
            read.reference_id, read.reference_start = 0, 100
            read.mapping_quality = 60
            read.cigartuples, read.query_sequence = [(0, 300)], "A" * 300
            read.set_tag("TR", locus)
            read.set_tag("AL", allele)
            out.write(read)
    pysam.index(str(bam))
    return (
        dict(sample="kid", trgt_signal=str(signal)),
        dict(trgt_directory=str(tmp_path)),
        bam,
    )


def vcf_rows(path):
    return [
        line.split("\t")
        for line in Path(path).read_text().splitlines()
        if not line.startswith("#")
    ]


def test_prepare_indexed_trgt_boundaries_and_merge(tmp_path, monkeypatch):
    child, config, bam = trgt_inputs(tmp_path)
    caller = tmp_path / "caller.vcf"
    write_caller(caller)
    child["candidate_vcf"] = str(caller)
    calls = []

    def indexed_builder(*args, **kwargs):
        assert kwargs["indexed"] is True
        calls.append(kwargs["minimum"])
        return build_candidates(*args, **kwargs)

    monkeypatch.setattr("minisv.trio_prepare.build_candidates", indexed_builder)
    for minimum, deltas in [(30, [30, -30, 60]), (31, [60]), (50, [60])]:
        out = tmp_path / str(minimum)
        out.mkdir()
        combined = prepare_candidates(
            child, dict(config, minimum_variant_length=minimum), str(out)
        )
        rows = vcf_rows(combined)
        infos = [dict(item.split("=", 1) for item in row[7].split(";")) for row in rows]
        assert [int(info["SVLEN"]) for info in infos] == deltas
        if minimum == 30:
            assert [
                (row[1], row[4], info["END"], info["PARENT_ALLELE"])
                for row, info in zip(rows[:2], infos)
            ] == [("201", "<INS>", "201", "F:1"), ("201", "<DEL>", "250", "M:1")]
        for info in infos:
            if "PARENT_ALLELE" in info:
                assert read_names(info) == {"read1", "read2"}
                assert info["SUPPORT"] == "2"
        assert [int(row[1]) for row in rows] == sorted(int(row[1]) for row in rows)
        assert "##ALT=<ID=DEL," in Path(combined).read_text()
        summary = json.loads((out / "candidate_summary.json").read_text())
        assert summary["total_records"] == len(rows)
        assert all(".minisv-prepare-" not in item["path"] for item in summary["inputs"])
        compressed = str(out / "all_candidates.vcf.gz")
        pysam.tabix_compress(combined, compressed)
        pysam.tabix_index(compressed, preset="vcf")
    assert calls == [30, 31, 50]
    bam.with_suffix(".bam.bai").unlink()
    out = tmp_path / "missing-index"
    out.mkdir()
    with pytest.raises(ValueError, match="BAM index"):
        prepare_candidates(child, config, out)
    assert not (out / "all_candidates.vcf").exists()


@pytest.mark.parametrize("indexed", [False, True])
def test_build_candidates_scan_and_index_agree(tmp_path, indexed):
    child, _, bam = trgt_inputs(tmp_path)
    out, audit = tmp_path / "build.vcf", tmp_path / "audit.jsonl"
    build_candidates(
        child["trgt_signal"], str(bam), out, audit, minimum=30, indexed=indexed
    )
    assert len(vcf_rows(out)) == 2
    assert [json.loads(line)["reads"] for line in audit.read_text().splitlines()] == [
        2,
        2,
    ]


@pytest.mark.parametrize(
    "names,expected", [(("read1,read2",), 0), (("read1,read2", "read%2Ctwo"), 2)]
)
def test_comma_in_one_qname_cannot_bypass_unique_molecule_gate(
    tmp_path, names, expected
):
    child, config, _ = trgt_inputs(tmp_path, names=names, trid="repeat;comma,percent%")
    out = tmp_path / "out"
    out.mkdir()
    rows = vcf_rows(
        prepare_candidates(child, dict(config, minimum_variant_length=30), out)
    )
    assert len(rows) == expected
    if rows:
        info = dict(item.split("=", 1) for item in rows[0][7].split(";"))
        assert read_names(info) == set(names)
        assert info["TRID"] == "repeat%3Bcomma%2Cpercent%25"


@pytest.mark.parametrize("kind", ["direct", "symlink", "hardlink"])
@pytest.mark.parametrize(
    "generated",
    [
        "all_candidates.vcf",
        "candidate_summary.json",
        "trgt_allele_hypotheses.vcf",
        "allele_audit.jsonl",
    ],
)
def test_input_output_alias_rejected_without_modifying_inputs(
    tmp_path, kind, generated
):
    child, config, _ = trgt_inputs(tmp_path)
    caller = tmp_path / "caller.vcf"
    write_caller(caller)
    original = caller.read_bytes()
    out = tmp_path / "out"
    out.mkdir()
    target = out / generated
    if kind == "direct":
        target.write_bytes(original)
        caller = target
    elif kind == "symlink":
        target.symlink_to(caller)
    else:
        os.link(caller, target)
    child["candidate_vcf"] = str(caller)
    with pytest.raises(ValueError, match="collision"):
        prepare_candidates(child, config, out)
    assert caller.read_bytes() == original
    assert target.read_bytes() == original
    assert sorted(path.name for path in out.iterdir()) == [generated]


@pytest.mark.parametrize(
    "length,alt", [("60,-80", "<INS>,<DEL>"), (".", "<INS>"), (None, "<INS>")]
)
def test_invalid_caller_length_preserves_all_previous_results(tmp_path, length, alt):
    caller = tmp_path / "caller.vcf"
    write_caller(caller, length=length, alt=alt)
    out = tmp_path / "out"
    out.mkdir()
    previous = {
        "all_candidates.vcf": b"previous VCF\n",
        "candidate_summary.json": b"previous summary\n",
    }
    for name, content in previous.items():
        (out / name).write_bytes(content)
    with pytest.raises(
        ValueError, match=r"caller.vcf.*record caller-1.*one integer SVLEN"
    ):
        prepare_candidates(dict(candidate_vcf=str(caller)), {}, out)
    assert {path.name: path.read_bytes() for path in out.iterdir()} == previous


def test_caller_support_mismatch_rejected(tmp_path):
    caller = tmp_path / "caller.vcf"
    write_caller(caller, extra=";SUPPORT=1")
    with pytest.raises(ValueError, match="SUPPORT"):
        prepare_candidates(dict(candidate_vcf=str(caller)), {}, tmp_path)
    assert not (tmp_path / "all_candidates.vcf").exists()


def test_malformed_header_is_contextual_error(tmp_path):
    caller = tmp_path / "caller.vcf"
    caller.write_text("##fileformat=VCFv4.2\n##INFO=<Number=1,Type=Integer>\n")
    with pytest.raises(ValueError, match=r"caller.vcf:2.*requires ID"):
        prepare_candidates(dict(candidate_vcf=str(caller)), {}, tmp_path)


def test_missing_tsv_schema_leaves_no_outputs(tmp_path):
    signal = tmp_path / "signal.tsv"
    signal.write_text("trid\nunknown\n")
    with pytest.raises(ValueError, match="missing TSV columns"):
        build_candidates(
            signal,
            tmp_path / "missing.bam",
            tmp_path / "out.vcf",
            tmp_path / "audit.jsonl",
        )
    assert not (tmp_path / "out.vcf").exists()


@pytest.mark.parametrize("target", ["signal", "bam", "index", "audit"])
def test_builder_rejects_output_aliases(tmp_path, target):
    child, _, bam = trgt_inputs(tmp_path)
    audit = tmp_path / "audit.jsonl"
    audit.write_text("previous audit\n")
    protected = {
        "signal": Path(child["trgt_signal"]),
        "bam": bam,
        "index": bam.with_suffix(".bam.bai"),
        "audit": audit,
    }[target]
    original = protected.read_bytes()
    with pytest.raises(ValueError, match="collision"):
        build_candidates(child["trgt_signal"], bam, protected, audit, indexed=True)
    assert protected.read_bytes() == original


def test_bad_caller_does_not_publish_trgt_outputs(tmp_path):
    child, config, _ = trgt_inputs(tmp_path)
    caller = tmp_path / "caller.vcf"
    write_caller(caller, length=".")
    child["candidate_vcf"] = str(caller)
    out = tmp_path / "out"
    out.mkdir()
    previous = {
        name: b"existing output\n"
        for name in [
            "all_candidates.vcf",
            "candidate_summary.json",
            "trgt_allele_hypotheses.vcf",
            "allele_audit.jsonl",
        ]
    }
    for name, data in previous.items():
        (out / name).write_bytes(data)
    with pytest.raises(ValueError, match="one integer SVLEN"):
        prepare_candidates(child, dict(config, minimum_variant_length=30), out)
    assert {p.name: p.read_bytes() for p in out.iterdir()} == previous


@pytest.mark.parametrize(
    "setting", ["minimum_candidate_reads", "minimum_variant_length"]
)
@pytest.mark.parametrize("value", [0, -1, True, 1.5, "2"])
def test_invalid_candidate_config_leaves_inputs_untouched(tmp_path, setting, value):
    caller = tmp_path / "caller.vcf"
    write_caller(caller)
    original = caller.read_bytes()
    with pytest.raises(ValueError, match=setting):
        prepare_candidates(dict(candidate_vcf=str(caller)), {setting: value}, tmp_path)
    assert caller.read_bytes() == original
    assert not (tmp_path / "all_candidates.vcf").exists()


def test_unique_molecule_minimum_is_configurable(tmp_path):
    caller = tmp_path / "caller.vcf"
    write_caller(caller, names="a,a")
    assert (
        vcf_rows(prepare_candidates(dict(candidate_vcf=str(caller)), {}, tmp_path))
        == []
    )
    assert (
        len(
            vcf_rows(
                prepare_candidates(
                    dict(candidate_vcf=str(caller)),
                    dict(minimum_candidate_reads=1),
                    tmp_path,
                )
            )
        )
        == 1
    )
