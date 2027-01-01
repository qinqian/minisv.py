import csv
import gzip
import json
import random

import pysam
import pytest

from minisv.trio_equivalence import close_enough, deleted_template
from minisv.trio_locus import filter_locus
from minisv.trio_pipeline import validate
from tests.test_trio_molecule_counts import inputs
from tests.test_trio_pipeline import fixture_files


@pytest.mark.parametrize("key", ["reference", "index", "paf", "fasta"])
def test_protect_proof_inputs(tmp_path, key):
    data = inputs(tmp_path, ["a", "b", "c"], [60] * 3)
    ref = tmp_path / "ref.fa"
    paths = {
        "reference": ref,
        "index": tmp_path / "ref.fa.fai",
        "paf": tmp_path / "mom.paf",
        "fasta": tmp_path / "mom.fa",
    }
    target = paths[key]
    target.write_text("preserve")
    link = tmp_path / "out"
    link.hardlink_to(target)
    cfg = dict(
        reference=str(ref),
        father=dict(sample="f"),
        mother=dict(sample="m"),
        parent_haplotype_alignments={
            "F0": {"fasta": str(paths["fasta"]), "paf": str(paths["paf"])}
        },
    )
    with pytest.raises(ValueError, match="collision"):
        filter_locus(*data, link, tmp_path / "audit", flank=10, equivalence=cfg)
    assert target.read_text() == "preserve" and not (tmp_path / "audit").exists()


def test_exact_homology_requires_same_output_and_unique_anchors():
    rng = random.Random(225)
    left, right = ["".join(rng.choices("ACGT", k=200)) for _ in range(2)]
    deleted = "GTA" + "T" * 52
    seq = left + deleted + "GTA" + right
    assert deleted_template(seq, 55, "GTA") == left + "GTA" + right
    assert deleted_template(left + deleted + "GTC" + right, 55, "GTA") is None
    assert deleted_template(left + deleted + "GTA" + left, 55, "GTA") is None
    assert deleted_template(seq[:-1], 55, "GTA") is None


@pytest.mark.parametrize("errors,passes", [(16, True), (17, False)])
def test_c3_outer_anchor_error_boundary(errors, passes):
    assert close_enough("T" * errors + "C" * (200 - errors), "C" * 200) == passes


@pytest.mark.parametrize("value", ["false", 1, None])
def test_equivalence_needs_an_explicit_boolean(tmp_path, value):
    manifest, *_ = fixture_files(tmp_path)
    cfg = json.loads(manifest.read_text())
    cfg["c3_equivalence"] = value
    with pytest.raises(ValueError, match="c3_equivalence"):
        validate(cfg, recompute_local=True)


def test_non_deletion_does_not_gain_a_proof(tmp_path):
    vcf, bam, gsv = inputs(tmp_path, ["a", "b", "c"], [20, 60, 255])
    cfg = dict(
        reference="not-read.fa", father=dict(sample="f"), mother=dict(sample="m")
    )
    for mode in (False, True):
        audit = tmp_path / f"audit-{mode}"
        filter_locus(
            vcf,
            bam,
            gsv,
            tmp_path / f"result-{mode}",
            audit,
            flank=10,
            equivalence=cfg if mode else None,
        )
        header, row = audit.read_text().splitlines()
        assert "PASS_LOCUS_EVIDENCE" not in row
        assert ("sequence_check" in header) == mode


def deletion_case(root, reverse=False, problem="", *, length=160, homology=120):
    """A deletion whose query offsets overrun the original 100 bp pad."""
    from minisv.trio_equivalence import rc

    rng = random.Random(712)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    h = dna(homology)
    start = 500
    left = dna(start)
    ref = (
        left
        + h
        + dna(length - len(h) - 1)
        + ("A" if left[-1] != "A" else "G")
        + h
        + dna(700)
    )
    alt = ref[:start] + ref[start + length :]
    n = len(ref)
    a = n - start - length - len(h) if reverse else start
    fa = root / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    pysam.faidx(str(fa))
    paths = {}
    for key in ("F0", "F1", "M0", "M1"):
        path = root / f"{key}.fa"
        path.write_text(">ctg\n" + (rc(ref) if reverse else ref) + "\n")
        pysam.faidx(str(path))
        paf = root / f"{key}.paf"
        shift = int(problem == "off_by_one")
        orientation = "-" if reverse else "+"
        line = f"ctg\t{n}\t{0 if reverse else shift}\t{n-shift if reverse else n}\t{orientation}\tchr1\t{n+int(problem=='bad_length')}\t0\t{n-shift}\t{n-shift}\t{n-shift}\t60\ttp:A:P"
        if problem != "missing_cs":
            line += f"\tcs:Z::{n-shift}"
        paf.write_text((line + "\n") * (2 if problem == "two_paths" else 1))
        paths[key] = dict(fasta=str(path), paf=str(paf))
    cfg = dict(
        reference=str(fa),
        father={"sample": "dad"},
        mother={"sample": "mom"},
        parent_haplotype_alignments=paths,
    )
    vcf, bam, gsv = root / "calls.vcf", root / "sample.bam", root / "reads.gsv.gz"
    names = ["a,b", "a%2Cb", "third"]
    from minisv.trio_vcf import encode_info_value

    encoded = ",".join(map(encode_info_value, names))
    with pysam.AlignmentFile(
        bam, "wb", header={"SQ": [{"SN": "chr1", "LN": n}]}
    ) as dst, gzip.open(gsv, "wt") as out:
        for i, name in enumerate(names):
            r = pysam.AlignedSegment(dst.header)
            r.query_name = name
            r.reference_id = r.reference_start = 0
            r.flag = 16 if i == 1 and problem != "single_strand" else 0
            r.cigarstring = f"{start}M{length}D{n-start-length}M"
            r.mapping_quality = 60
            r.query_sequence = alt
            dst.write(r)
            lo = len(alt) - start - len(h) if r.is_reverse else start
            strand = "-" if reverse != r.is_reverse else "+"
            extra = "qoff_l=0;" if problem == "duplicate_offset" else ""
            row = f"dad.hap1.ctg\t{a}\t{a+length}\t{name}\t30\t{strand}\tSVTYPE=DEL;SVLEN=-{length};{extra}qoff_l={lo};qoff_r={lo+len(h)};tsd_len={len(h)};tsd_seq={rc(h) if reverse else h}\n"
            out.write(row * (2 if problem == "duplicate_gsv" else 1))
    pysam.index(str(bam))
    anchor = "N" if problem != "wrong_ref" else ("A" if ref[start - 1] != "A" else "G")
    info = f"SVTYPE=DEL;SVLEN=-{length};END={start+length};RNAMES={encoded};MINISV_INFO_ENCODING=percent"
    if problem == "mixed_basis":
        info += ";DELTA_BASIS=REFERENCE;SVLEN_SOURCE=PARENT_ALLELE"
    if problem == "repeat":
        info += ";TRID=chr1_499_660_test"
    vcf.write_text(f"chr1\t{start}\tdel\t{anchor}\t<DEL>\t.\tPASS\t{info}\n")
    return (vcf, bam, gsv), cfg


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize(
    "problem",
    [
        "",
        "off_by_one",
        "missing_cs",
        "bad_length",
        "wrong_ref",
        "two_paths",
        "duplicate_offset",
        "duplicate_gsv",
        "single_strand",
        "mixed_basis",
        "repeat",
    ],
)
def test_deletion_proof_requires_same_projected_locus(tmp_path, reverse, problem):
    data, cfg = deletion_case(tmp_path, reverse, problem)
    out, audit = tmp_path / "out", tmp_path / "audit"
    filter_locus(*data, out, audit, equivalence=cfg)
    with audit.open() as f:
        [row] = csv.DictReader(f, delimiter="\t")
    if problem:
        assert row["status"] != "PASS_LOCUS_EVIDENCE"
        assert not out.read_bytes()
    else:
        assert row["route"] == "EXACT_JUNCTION"
        assert row["matching_reads"] == "3" and row["original_matches"] == "0"
        assert row["matching_read_names"] == "a%252Cb,a%2Cb,third"
        assert out.read_bytes() == data[0].read_bytes()


@pytest.mark.parametrize("problem", ["", "off_by_one"])
def test_existing_long_homology_pass_is_checked(tmp_path, problem):
    data, cfg = deletion_case(tmp_path, problem=problem)
    vcf = data[0]
    vcf.write_text(
        vcf.read_text().replace("chr1\t500", "chr1\t550").replace("END=660", "END=710")
    )
    out, audit = tmp_path / "out", tmp_path / "audit"
    filter_locus(*data, out, audit, equivalence=cfg)
    with audit.open() as f:
        [row] = csv.DictReader(f, delimiter="\t")
    assert row["original_matches"] == "3"
    assert row["route"] == ("SEQUENCE_HOLD" if problem else "VERIFIED_LEGACY")
    assert bool(out.read_bytes()) == (not problem)


def test_require_ordered_assembly_inputs_when_computing_c3(tmp_path):
    manifest, *_ = fixture_files(tmp_path)
    cfg = json.loads(manifest.read_text())
    child = cfg["children"][0]
    child.pop("c3_vcf", None)
    child["candidate_vcf"] = str(manifest)
    cfg["c3_equivalence"] = True
    with pytest.raises(ValueError, match="c3_equivalence"):
        validate(cfg)
    subdir = tmp_path / "mock"
    subdir.mkdir()
    _, other = deletion_case(subdir)
    cfg["parent_haplotype_alignments"] = other["parent_haplotype_alignments"]
    cfg["parent_assemblies"] = [
        x["fasta"] for x in cfg["parent_haplotype_alignments"].values()
    ]
    cfg["parent_assemblies"].reverse()
    with pytest.raises(ValueError, match="ordered parental FASTAs"):
        validate(cfg)


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("shift", [120, -120])
@pytest.mark.parametrize("flank", [49, 50, 199, 200])
def test_equivalent_short_parental_deletion(tmp_path, role, shift, flank):
    from minisv.trio_c3_only import review_deletion
    from tests.test_trio_c3_only import calls, concrete_call, indexed_trio

    rng = random.Random(505)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    h = dna(120)
    ref = dna(499) + "A" + h + "C" + dna(38) + "G" + h + "T" + dna(599)
    size = 160
    x = 500 if shift > 0 else 620
    y = x + shift
    alt = ref[:x] + ref[x + size :]
    assert alt == ref[:y] + ref[y + size :]
    data = {r: [(f"{r}{i}", 0, f"{len(ref)}M", ref) for i in range(12)] for r in "FM"}
    data["C"] = [(f"C{i}", 0, f"{x}M{size}D{len(ref)-x-size}M", alt) for i in range(6)]
    left, right = (flank, 250) if shift > 0 else (250, flank)
    data[role].append(
        ("carrier", y - left, f"{left}M{size}D{right}M", alt[y - left : y + right])
    )
    call = concrete_call(calls()[0], ref, x, x + size)
    job = ([call], *indexed_trio(tmp_path, ref, data), 0.08, "family")
    base = review_deletion(job)
    event = review_deletion(job, equivalent_junctions=True)
    assert event["flank_recheck"] == base["flank_recheck"]
    assert (event["tier"] == "HIGH_CONFIDENCE_CANDIDATE") == (flank == 49)
    if flank == 50:
        audit = event["parent_placement_check"][role]
        assert audit["status"] == "MATCH"
        assert audit["equivalent_matches"] == [dict(name="carrier", start=y, flank=50)]
        assert event["tier"] == "REVIEW_REQUIRED"


def test_a_single_ambiguous_read_can_be_decisive(tmp_path):
    data, cfg = deletion_case(tmp_path, problem="off_by_one")
    vcf, _, gsv = data
    vcf.write_text(
        vcf.read_text().replace("chr1\t500", "chr1\t550").replace("END=660", "END=710")
    )
    with gzip.open(gsv, "rt") as f:
        first, *others = f.readlines()
    with gzip.open(gsv, "wt") as f:
        f.write(first)
        for row in others:
            f.write(row.split(";tsd_len")[0] + "\n")
    audit = tmp_path / "audit"
    filter_locus(*data, tmp_path / "out", audit, equivalence=cfg)
    assert "SEQUENCE_HOLD" in audit.read_text()
