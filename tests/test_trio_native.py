"""Native candidates, independent evidence and the installed family adapter."""
import gzip
import json
import sys
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from minisv.denovo_cli import cli
from minisv.trio_pipeline import _native_inputs, run, validate
from minisv.trio_tr_candidates import histogram, intervals, prepare
from minisv.trio_tr_consensus import phase_pair
from minisv.trio_tr_genotype import genotype, split_phase
from minisv.trio_tr_reads import Observation, observations, project
from minisv.trio_tr_vcf import NativeLocus, header, read_native, record


@pytest.fixture
def reference(tmp_path):
    path = tmp_path / "ref.fa"
    path.write_text(">chr1\n" + "ACGT" * 250 + "\n")
    pysam.faidx(str(path))
    return str(path)


@pytest.fixture
def event():
    return dict(
        sample="kid",
        chrom="chr1",
        start=400,
        end=500,
        ranked_delta=30,
        route="adaptive",
        names=["x,y", "x%2Cy"],
        depth=2,
    )


def write(path, reference, event):
    with pysam.FastaFile(reference) as ref, path.open("w") as f:
        for line in header(ref, "kid", ("dad", "mom")):
            print(line, file=f)
        print(record(ref, "kid", 0, event), file=f)
    return str(path)


@pytest.mark.parametrize("delta", [30, -30, -50000, 50000])
@pytest.mark.parametrize("route", ["adaptive", "supplement"])
def test_round_trip(reference, event, tmp_path, delta, route):
    event.update(ranked_delta=delta, route=route)
    path = write(tmp_path / "in.vcf", reference, event)
    with gzip.open(path + ".gz", "wt") as out:
        out.write(Path(path).read_text())
    a = read_native(path, reference, "kid", ("dad", "mom"))
    assert a == read_native(path + ".gz", reference, "kid", ("dad", "mom"))
    (t,) = a["chr1_400_500_native"]
    assert set(t.pop("names")) == set(event.pop("names"))
    assert t == event
    with pysam.VariantFile(path) as vcf:
        row = next(vcf)
        assert row.pos == 401 and row.stop == (401 if delta > 0 else 500)
        assert row.info["SVLEN"] == delta


@pytest.mark.parametrize(
    "change",
    [
        {"ranked_delta": 0},
        {"ranked_delta": 29},
        {"ranked_delta": -29},
        {"ranked_delta": True},
        {"ranked_delta": 50001},
        {"ranked_delta": 30.0},
        {"route": "assembly41"},
        {"start": 0},
        {"start": 500},
        {"end": 1001},
        {"chrom": "chrX"},
        {"sample": "mom"},
        {"names": ["p/1/ccs", "p/1/20_25"]},
        {"names": ["p/1/ccs", "p/1/ccs"]},
        {"names": ["a b", "c"]},
        {"names": ["a", "*"]},
        {"names": ["a", "."]},
        {"names": ["a"], "depth": 1},
        {"depth": 2.0},
        {"depth": 3},
    ],
)
def test_record_contract(reference, event, change):
    with pysam.FastaFile(reference) as ref, pytest.raises(ValueError):
        record(ref, "kid", 0, dict(event, **change))


@pytest.mark.parametrize(
    ("before", "after"),
    [
        ("SVLEN=30", "SVLEN=."),
        ("SVLEN=30", "SVLEN=30,31"),
        ("SVLEN=30", "SVLEN=4294967326"),
        ("END=401", "END=2147483648"),
        ("SUPPORT=2", "SUPPORT=4294967298"),
        ("SVLEN=30", "SVLEN=-30"),
        ("SVLEN=30", "SVLEN=30;SVLEN=30"),
        ("SVLEN=30", "SVLEN=-120;SVLEN=30"),
        ("RNAMES=", "RNAMES=unrelated;RNAMES="),
        ("SVTYPE=INS", "SVTYPE=DEL;SVTYPE=INS"),
        ("SUPPORT=2", "SUPPORT=1;SUPPORT=2"),
        ("SVLEN=30;", ""),
        ("SVTYPE=INS", "SVTYPE=DEL"),
        ("END=401", "END=500"),
        ("SUPPORT=2", "SUPPORT=3"),
        ("RNAMES=", "RNAMES=,"),
        ("TR_ROUTE=adaptive", "TR_ROUTE=unsupported"),
        ("TRID=chr1_400", "TRID=chr1_399"),
        ("kid.Native.0", "dad.Native.0"),
        ("ORIGIN_RESOLVED=0", "ORIGIN_RESOLVED=1"),
        ("DELTA_BASIS=PARENT_ALLELE", "DELTA_BASIS=REFERENCE"),
        ("percent;", "none;"),
        ("\tA\t<INS>", "\tC\t<INS>"),
        ("\tPASS\t", "\tLowQual\t"),
        ("x%2Cy", "x%2"),
        ("<INS>\t", "<INS>,<DEL>\t"),
    ],
)
def test_malformed_candidate_has_path_line_and_id(
    reference, event, tmp_path, before, after
):
    path = Path(write(tmp_path / "bad.vcf", reference, event))
    text = path.read_text()
    assert before in text.splitlines()[-1]
    path.write_text(text.replace(before, after))
    with pytest.raises(ValueError, match=r"bad\.vcf:\d+ record .*Native"):
        read_native(path, reference, "kid", ("dad", "mom"))


def test_native_reader_requires_existing_fasta_index(reference, event, tmp_path):
    path = write(tmp_path / "in.vcf", reference, event)
    idx = Path(reference + ".fai")
    idx.unlink()
    with pytest.raises(ValueError, match="index required"):
        read_native(path, reference, "kid", ("dad", "mom"))
    assert not idx.exists()


def test_signed_vcf_endpoint_limit(event, tmp_path):
    class LongContig:
        def get_reference_length(self, chrom):
            return 2**32

        def fetch(self, chrom, start, end):
            return "A"

    ref = LongContig()
    bed = tmp_path / "bound.bed"
    for end in (2**31 - 1, 2**31, 2**32 - 1):
        values = dict(event, start=end - 100, end=end, ranked_delta=-30)
        bed.write_text(f"chr1 {end-100} {end}\n")
        if end == 2**31 - 1:
            assert f"END={end};" in record(ref, "kid", 0, values)
            assert list(intervals(bed, ref)) == [("chr1", end - 100, end)]
        else:
            with pytest.raises(ValueError):
                record(ref, "kid", 0, values)
            with pytest.raises(ValueError):
                list(intervals(bed, ref))


def test_header_and_record_duplicates(reference, event, tmp_path):
    path = Path(write(tmp_path / "bad.vcf", reference, event))
    text = path.read_text()
    path.write_text(text + text.splitlines()[-1] + "\n")
    with pytest.raises(ValueError, match="duplicate ID"):
        read_native(path, reference, "kid", ("dad", "mom"))
    for change in ("ID=TRID", "##reference=", "##contig", "##fileformat", "##source="):
        path.write_text(text.replace(change, "bad"))
        with pytest.raises(ValueError, match="header"):
            read_native(path, reference, "kid", ("dad", "mom"))


@pytest.mark.parametrize(
    "bed",
    [
        "",
        "chrX\t400\t500",
        "chr1\t0\t1",
        "chr1\t400\t400",
        "chr1 1 1001",
        "chr1 400 500\nchr1 400 500",
        "chr1 a b",
        "chr1 4_00 500",
        "chr1 400 +500",
        "chr2 400 500",
    ],
)
def test_catalog_rejections(reference, tmp_path, bed):
    p = tmp_path / "bad.bed"
    p.write_text(bed)
    with pysam.FastaFile(reference) as ref, pytest.raises(ValueError, match="bad.bed"):
        list(intervals(p, ref))


def make_read(name, reverse=False, insert=0):
    r = pysam.AlignedSegment()
    r.reference_id = 0
    r.reference_start = 0
    r.flag = 16 if reverse else 0
    r.query_name = name
    r.mapping_quality = 60
    seq = "ACGT" * 250
    r.query_sequence = seq[:450] + "G" * insert + seq[450:]
    r.cigarstring = f"450M{insert}I550M" if insert else "1000M"
    return r


def test_projection_is_inclusive_at_either_cut():
    r = make_read("r", insert=30)
    assert project(r, 400, 450) == (400, 480)
    assert project(r, 450, 500) == (450, 530)
    assert project(r, 451, 500) == (481, 530)
    with pytest.raises(ValueError):
        project(r, 0, 1001)


def align(tmp_path, sample, reads):
    p = str(tmp_path / (sample + ".bam"))
    h = dict(
        HD=dict(VN="1.6", SO="coordinate"),
        SQ=[dict(SN="chr1", LN=1000)],
        RG=[dict(ID=sample, SM=sample)],
    )
    with pysam.AlignmentFile(p, "wb", header=h) as out:
        for r in reads:
            out.write(r)
    pysam.index(p)
    return dict(bam=p, sample=sample)


@pytest.mark.parametrize("ps", [0, 2**31 - 1, 2**31, 2**32 - 1])
@pytest.mark.parametrize("other", [0, 2])
def test_native_unsigned_phase_blocks(tmp_path, reference, ps, other):
    reads = []
    for i in range(12):
        r = make_read(f"r{i}", bool(i % 2), 30 if i < 6 else 0)
        r.set_tag("HP", 1 if i < 6 else 2)
        r.set_tag("PS", 100 if i < other else ps, value_type="I")
        reads.append(r)
    path = align(tmp_path, "kid", reads)["bam"]
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(
        path, require_index=True
    ) as bam:
        rows = observations(bam, ref, "chr1", 400, 500)
    assert [(x.hp, x.ps) for x in rows] == [
        (r.get_tag("HP"), r.get_tag("PS")) for r in reads
    ]
    assert phase_pair(rows) == split_phase(rows) == [rows[other:6], rows[6:]]
    model = genotype(reference, path, "kid", "chr1", 400, 500, [], parent=False)
    assert model["phase_pair"] and model["depths"] == [6 - other, 6]
    assert model["al"] == [130, 100]


@pytest.mark.parametrize("hp,ps", [(0, 1), (3, 1), (1, -1), (1, 1.0), (1.0, 1)])
def test_invalid_native_phase_pair(tmp_path, reference, hp, ps):
    r = make_read("r")
    r.set_tag("HP", hp)
    r.set_tag("PS", ps)
    m = align(tmp_path, "kid", [r])
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(
        m["bam"]
    ) as bam, pytest.raises(ValueError, match="Ambiguous phase"):
        observations(bam, ref, "chr1", 400, 500)


@pytest.mark.parametrize("tag", ["HP", "PS"])
@pytest.mark.parametrize("reverse", [True, False])
def test_duplicate_phase_tag_cannot_supply_support(tmp_path, reference, tag, reverse):
    r = make_read("r")
    tags = [("HP", 1), ("PS", 42), (tag, 2)]
    r.set_tags(tags[::-1] if reverse else tags)
    m = align(tmp_path, "kid", [r])
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(
        m["bam"]
    ) as bam, pytest.raises(ValueError, match="Ambiguous phase"):
        observations(bam, ref, "chr1", 400, 500)


@pytest.mark.parametrize("bad_first", [True, False])
@pytest.mark.parametrize("reason", ["unknown_mapq", "masked_core"])
def test_alias_order_does_not_restore_a_molecule(
    tmp_path, reference, bad_first, reason
):
    good, bad = make_read("movie/8/ccs"), make_read("movie/8/0_1000")
    if reason == "masked_core":
        bad.query_sequence = "N" * 1000
    else:
        bad.mapping_quality = 255
    rows = [bad, good] if bad_first else [good, bad]
    m = align(tmp_path, "kid", rows + [make_read("keep")])
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(m["bam"]) as bam:
        assert [r.name for r in observations(bam, ref, "chr1", 400, 500)] == ["keep"]


def test_soft_clip_cannot_mimic_insertion(tmp_path, reference):
    bad = make_read("internal", insert=30)
    bad.cigarstring = "450M30S550M"
    good = make_read("terminal")
    good.query_sequence = "C" * 30 + good.query_sequence
    good.cigarstring = "30S1000M"
    m = align(tmp_path, "kid", [bad, good])
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(m["bam"]) as bam:
        assert histogram(bam, "chr1", 400, 500) == {0: 1}
        assert [r.name for r in observations(bam, ref, "chr1", 400, 500)] == [
            "terminal"
        ]


def test_repeated_molecule_or_unknown_mapq(tmp_path, reference):
    q = make_read("q")
    q.mapping_quality = 255
    m = align(
        tmp_path,
        "kid",
        [make_read("a/42/ccs"), make_read("a/42/10_23"), q, make_read("b")],
    )
    with pysam.FastaFile(reference) as ref, pysam.AlignmentFile(m["bam"]) as bam:
        assert [r.name for r in observations(bam, ref, "chr1", 400, 500)] == ["b"]


def test_single_phase_set_and_minimum_coverage():
    def obs(i, h, p):
        return Observation(str(i), "A", "", "", False, 100, h, p)

    first = [obs(i, 1, 1) for i in range(3)]
    second = [obs(i + 3, 2, 1) for i in range(3)]
    assert phase_pair(first + second) == [first, second]
    assert phase_pair(first + second[:2]) is None
    assert phase_pair(first + [obs(i + 3, 2, 2) for i in range(3)]) is None


@pytest.fixture
def trio(tmp_path, reference):
    def member(name):
        rows = []
        for i in range(12):
            r = make_read(
                name + str(i), bool(i % 2), 30 if name == "kid" and i < 6 else 0
            )
            r.set_tags([("HP", 1 if i < 6 else 2), ("PS", 123)])
            rows.append(r)
        return align(tmp_path, name, rows)

    c3 = tmp_path / "empty.vcf"
    c3.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    return dict(
        reference=reference,
        father=member("dad"),
        mother=member("mom"),
        children=[
            dict(member("kid"), c3_vcf=str(c3), native_vcf=str(tmp_path / "kid.vcf"))
        ],
        minimum_variant_length=30,
    )


def test_cli_preparation_and_fresh_pipeline(tmp_path, trio):
    bed = tmp_path / "regions.bed"
    bed.write_text("chr1\t400\t500\n")
    path = tmp_path / "kid.vcf"
    manifest = tmp_path / "family.json"
    manifest.write_text(json.dumps(trio))
    args = [
        "prepare-native",
        "-m",
        str(manifest),
        "--child",
        "kid",
        "--catalog",
        str(bed),
        "-o",
        str(path),
    ]
    result = CliRunner().invoke(cli, args)
    assert result.exit_code == 0, result.output
    assert json.loads(result.output)["records"] == 1
    assert "SVLEN=30;" in path.read_text()
    before = path.read_bytes()
    assert CliRunner().invoke(cli, args).exit_code != 0
    assert path.read_bytes() == before
    if "minisv_poa" not in sys.modules:
        try:
            __import__("minisv_poa")
        except ImportError:
            with pytest.raises(RuntimeError, match="native_tr"):
                validate(trio)
            return
    summary = run(manifest, tmp_path / "run", workers=1, recompute_local=True)
    assert summary["local_files"] == 1
    model = json.loads(
        next((tmp_path / "run/children/kid/local").glob("*.json")).read_text()
    )
    assert sorted(model["family"]["C"]["al"]) == [100, 130]
    assert model["reads"] == {"C": [], "F": [], "M": []}
    assert all(model["full_reads"].values())


def test_no_extension_is_an_explicit_error(trio, tmp_path, event, monkeypatch):
    write(tmp_path / "kid.vcf", trio["reference"], event)
    monkeypatch.setitem(sys.modules, "minisv_poa", None)
    with pytest.raises(RuntimeError, match="native_tr"):
        validate(trio)


@pytest.mark.parametrize(
    "key",
    [
        "candidate_vcf",
        "trgt_signal",
        "local_directory",
        "native_v41_directory",
        "_native_events",
    ],
)
def test_mixed_inputs_rejected(tmp_path, trio, event, key):
    write(tmp_path / "kid.vcf", trio["reference"], event)
    child = trio["children"][0]
    with pytest.raises(ValueError, match="native_vcf"):
        _native_inputs(trio, dict(child, **{key: "a"}))


def test_protect_existing_outputs_and_partial_files(trio, tmp_path):
    p = tmp_path / "protected.vcf"
    p.hardlink_to(Path(trio["reference"]))
    bed = tmp_path / "bad.bed"
    bed.write_text("chr1 400 500\nchr1 500 500\n")
    with pytest.raises(ValueError, match="unused"):
        prepare(trio, "kid", bed, p)
    target = tmp_path / "fresh.vcf"
    with pytest.raises(ValueError, match="bad.bed"):
        prepare(trio, "kid", bed, target)
    assert not target.exists()
    target.symlink_to(tmp_path / "missing")
    with pytest.raises(ValueError, match="unused"):
        prepare(trio, "kid", bed, target)


def test_family_binding(event):
    src = NativeLocus(
        "in.vcf",
        "ref",
        (("F", "dad", "f"), ("M", "mom", "m"), ("C", "kid", "c")),
        (event,),
    )
    with pytest.raises(ValueError, match="mismatch"):
        src.family(
            [("F", "mom"), ("M", "dad"), ("C", "kid")],
            "chr1",
            400,
            500,
            "chr1_400_500_native",
        )


def test_wrong_parents_rejected(reference, event, tmp_path):
    path = write(tmp_path / "kid.vcf", reference, event)
    with pytest.raises(ValueError, match="header"):
        read_native(path, reference, "kid", ("mom", "dad"))


def test_stale_child_molecules_cannot_enter_phased_genotype(reference, event, trio):
    with pytest.raises(ValueError, match="support does not match BAM"):
        genotype(
            reference,
            trio["children"][0]["bam"],
            "kid",
            "chr1",
            400,
            500,
            [event],
            parent=False,
        )


def test_native_cache_requires_fresh_bams(trio, tmp_path):
    d = tmp_path / "cache"
    d.mkdir()
    (d / "x.json").write_text(json.dumps({"family": {"C": {"provider": "native_v41"}}}))
    c = trio["children"][0]
    c.pop("native_vcf")
    c["local_directory"] = str(d)
    p = tmp_path / "config.json"
    p.write_text(json.dumps(trio))
    with pytest.raises(ValueError, match="fresh family"):
        run(p, tmp_path / "out", workers=1)
    assert not (tmp_path / "out/high_confidence_candidates.jsonl").exists()
