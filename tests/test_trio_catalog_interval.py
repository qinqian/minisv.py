"""Follow the original TRGT span through candidate preparation and review."""

import gzip
import json

import pysam
import pytest

from minisv.trio_io import extract_candidate_reads
from minisv.trio_locus import candidate_region
from minisv.trio_pipeline import read_records, run
from minisv.trio_prepare import prepare_candidates
from minisv.trio_types import normalize_record
from minisv.trio_vcf import decode_info_value
from tests import test_trio_review as trio
from tests.test_trio_candidate_inputs import trgt_inputs


@pytest.mark.parametrize("trid", ["HTT", "1-200-250-CAG", "a;b,c%25", "chr1_200_250_x"])
def test_parent_deltas_share_interval_but_keep_event_end(tmp_path, trid):
    child, config, _ = trgt_inputs(tmp_path, trid=trid)
    config["minimum_variant_length"] = 30
    merged = prepare_candidates(child, config, tmp_path)
    for path in [tmp_path / "trgt_allele_hypotheses.vcf", merged]:
        rows = list(read_records(path))
        assert len(rows) == 2
        for fields, info in rows:
            assert fields[1] == "201"
            assert decode_info_value(info, "TRID") == trid
            assert info["END"] == {"INS": "201", "DEL": "250"}[info["SVTYPE"]]
            assert candidate_region(fields, info) == (200, 250)
        with pysam.VariantFile(str(path)) as vcf:
            assert sorted(r.stop for r in vcf) == [201, 250]


def test_indexed_read_recovery_near_right_edge(tmp_path):
    child, config, _ = trgt_inputs(tmp_path)
    config["minimum_variant_length"] = 30
    path = tmp_path / "signal.tsv"
    header, ins, _ = path.read_text().splitlines()
    path.write_text(header + "\n" + ins.replace("\t250\t", "\t3000\t") + "\n")
    merged = prepare_candidates(child, config, tmp_path)
    bam = tmp_path / "reads.bam"
    with pysam.AlignmentFile(
        bam, "wb", header={"SQ": [dict(SN="chr1", LN=10000)]}
    ) as out:
        for name in ("read1", "read2"):
            r = pysam.AlignedSegment()
            r.query_name = name
            r.reference_id, r.reference_start = 0, 2900
            r.query_sequence, r.cigarstring = "A" * 200, "200M"
            out.write(r)
    pysam.index(str(bam))
    stats = extract_candidate_reads(merged, bam, tmp_path / "out.fq.gz", threads=1)
    assert stats["found"] == 2
    assert stats["recovered_by_full_scan"] == 0


@pytest.mark.parametrize(
    "trid",
    ["HTT", "chr1_300_400_demo", pytest.param("1-300-400-" + "CAG" * 195, id="long")],
)
def test_raw_trio_recompute_and_c3(tmp_path, monkeypatch, trid):
    monkeypatch.setattr(trio, "TRID", trid)
    inputs = tmp_path / "inputs"
    trio.make_inputs(inputs)
    signal = inputs / "signal.tsv"
    signal.write_text(
        "chrom\tstart\tend\ttrid\tdenovo_status\tindex\tchild_AL\tfather_AL\tmother_AL\tallele_origin\n"
        f"chr1\t300\t400\t{trid}\tY:+\t0\t150,100\t100,100\t100,100\tF:1\n"
    )
    bam = inputs / "kid.spanning.sorted.bam"
    tagged = inputs / "tagged.bam"
    with pysam.AlignmentFile(bam) as source, pysam.AlignmentFile(
        tagged, "wb", template=source
    ) as out:
        for i, read in enumerate(source):
            read.set_tag("AL", int(i >= 3))
            out.write(read)
    tagged.replace(bam)
    pysam.index(str(bam))
    paf, gsv = inputs / "parent.paf", inputs / "parent.gsv.gz"
    with gzip.open(gsv, "wt") as evidence, paf.open("w") as mappings:
        for i in range(3):
            strand = "-" if i % 2 else "+"
            start, end = (650, 700) if i % 2 else (350, 400)
            evidence.write(
                f"p\t350\t350\tkid{i}\t60\t{strand}\tSVTYPE=INS;SVLEN=50;qoff_l={start};qoff_r={end}\n"
            )
            mappings.write(
                f"kid{i}\t1050\t0\t1050\t+\tp\t1000\t0\t1000\t1000\t1050\t60\n"
            )

    def member(sample):
        return dict(sample=sample, bam=str(inputs / f"{sample}.bam"))

    kid = dict(
        member("kid"), trgt_signal=str(signal), parent_paf=str(paf), parent_gsv=str(gsv)
    )
    config = dict(
        reference=str(inputs / "ref.fa"),
        trgt_directory=str(inputs),
        father=member("dad"),
        mother=member("mom"),
        children=[kid],
    )
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(config))
    dest = tmp_path / "review"
    run(manifest, dest, workers=1, recompute_local=True)
    (path,) = (dest / "children" / "kid" / "local").glob("*.json")
    locus = json.loads(path.read_text())
    assert locus["trid"] == trid
    assert (locus["start"], locus["end"]) == (300, 400)
    (event,) = json.loads((dest / "c3_audit.json").read_text())
    assert event["overlapping_local_loci"] == [trid]


def test_long_trid_filenames_keep_identity_and_path_validation():
    from minisv.trio_local import local_filename

    assert local_filename("a" * 250) == "a" * 250 + ".json"
    long_id = "é" * 126
    name = local_filename(long_id)
    assert len(name.encode()) <= 255
    assert name != local_filename(name[:-5])
    assert name != local_filename(long_id + "x")
    assert local_filename(long_id, "kid") != local_filename(long_id, "sib")
    with pytest.raises(ValueError, match="Invalid file component"):
        local_filename("../" + long_id)


@pytest.mark.parametrize(
    "bounds",
    [
        "MINISV_TR_START=200",
        "MINISV_TR_END=250",
        "MINISV_TR_START;MINISV_TR_END",
        "MINISV_TR_START=200;MINISV_TR_END=250;MINISV_TR_END=250",
        "MINISV_TR_START=-1;MINISV_TR_END=250",
        "MINISV_TR_START=199;MINISV_TR_END=250",
        "MINISV_TR_START=200;MINISV_TR_END=200",
        "MINISV_TR_START=200;MINISV_TR_END=199",
        "MINISV_TR_START=200;MINISV_TR_END=250,260",
        "MINISV_TR_START=200;MINISV_TR_END=2147483648",
    ],
)
def test_bad_explicit_interval_cannot_fall_back_to_trid(bounds):
    info = f"SVTYPE=INS;END=201;SVLEN=30;TRID=chr1_200_250_demo;{bounds}"
    with pytest.raises(ValueError, match="record bad"):
        normalize_record(["chr1", "201", "bad", "N", "<INS>", ".", "PASS", info])


@pytest.mark.parametrize("kind,end", [("INS", "250"), ("DEL", "201")])
def test_catalog_bounds_cannot_override_invalid_event_end(kind, end):
    info = dict(
        TRID="HTT", SVTYPE=kind, END=end, MINISV_TR_START="200", MINISV_TR_END="250"
    )
    with pytest.raises(ValueError, match="END"):
        candidate_region(["chr1", "201"], info)
