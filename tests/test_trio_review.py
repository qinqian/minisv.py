"""Synthetic indexed trio for the local allele workflow. No HP or PS tags."""

import argparse
import json
from pathlib import Path

import pysam
import pytest

from minisv.trio_finalize import process_locus, run
from minisv.trio_local import compare_locus, run_loci
from minisv.trio_review import assign_tiers, review, review_cache

SAMPLES = {"C": "kid", "F": "dad", "M": "mom"}
TRID = "chr1_300_400_demo"
ALT = "A" * 50 + "G" * 50 + "A" * 50


def write_calls(root, sample, gt):
    vcf = root / f"{sample}.sorted.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##INFO=<ID=TRID,Number=1,Type=String,Description="Locus">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=AL,Number=.,Type=Integer,Description="Lengths">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        f"chr1\t300\t.\t{'A'*101}\tA{ALT},A{'T'*100}\t.\tPASS\tTRID={TRID}\tGT:AL\t{gt}\n"
    )
    pysam.tabix_index(str(vcf), preset="vcf", force=True)


def make_inputs(root, condition="positive"):
    root.mkdir()
    ref = root / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 1000 + "\n")
    pysam.faidx(str(ref))
    (root / "loci.tsv").write_text(
        "child\tfather\tmother\tchrom\tstart\tend\ttrid\n"
        f"kid\tdad\tmom\tchr1\t300\t400\t{TRID}\n"
    )
    for role, sample in SAMPLES.items():
        gt = {"F": "0/0:100,100", "M": "2/2:100,100", "C": "1/2:100,150"}[role]
        write_calls(root, sample, gt)
        header = {"SQ": [dict(SN="chr1", LN=1000)], "RG": [dict(ID="rg", SM=sample)]}
        for trimmed in (False, True):
            path = root / (sample + (".spanning.sorted.bam" if trimmed else ".bam"))
            with pysam.AlignmentFile(path, "wb", header=header) as bam:
                depth = 9 if role == "M" and condition == "shallow" else 12
                for i in range(depth):
                    read = pysam.AlignedSegment()
                    read.query_name = f"{sample}{i}"
                    read.reference_id = 0
                    read.reference_start = 280 if trimmed else 0
                    read.mapping_quality = 60
                    read.flag = (
                        0 if trimmed or condition == "one_strand" else 16 * (i % 2)
                    )
                    target = (role == "C" and i < 3) or (
                        role == "F" and condition == "parent" and i == 0
                    )
                    seq = ALT if target else ("A" if role == "F" else "T") * 100
                    left, right = (20, 20) if trimmed else (300, 600)
                    read.query_sequence = "A" * left + seq + "A" * right
                    read.cigarstring = (
                        f"{left+50}M50I{right+50}M" if target else f"{left+right+100}M"
                    )
                    read.set_tag("RG", "rg")
                    if trimmed:
                        read.set_tag("TR", TRID)
                        read.set_tag("FL", [20, 20])
                    bam.write(read)
                    if condition == "duplicate" and role == "C" and i == 0:
                        bam.write(read)
            pysam.index(str(path))


def prepare(inputs, out):
    out.mkdir()
    bams = {
        role: str((inputs / f"{name}.bam").resolve()) for role, name in SAMPLES.items()
    }
    manifest = out / "bams.tsv"
    manifest.write_text(
        "sample\tbam\n" + "".join(f"{SAMPLES[k]}\t{path}\n" for k, path in bams.items())
    )
    run_loci(inputs, inputs / "loci.tsv", out / "local", manifest)
    path = out / "local" / f"kid.{TRID}.json"
    return path, bams


def replay(inputs, out):
    path, _ = prepare(inputs, out)
    manifest = out / "family.json"
    manifest.write_text(
        json.dumps(dict(samples=[dict(sample="kid", local_directory=str(path.parent))]))
    )
    run(manifest, out / "sweep", workers=1)
    events = [
        json.loads(line)
        for line in (out / "sweep/all_local_events.jsonl").read_text().splitlines()
    ]
    assert len(events) == 1
    local = json.loads(path.read_text())
    assert all(local["reads"][role] for role in SAMPLES)
    reviewed = review_cache(path, inputs / "ref.fa")
    assert reviewed[0]["event_id"] == events[0]["event_id"]
    event = assign_tiers(reviewed)[0]
    (out / "review.json").write_text(json.dumps(event, indent=2) + "\n")
    return event


@pytest.mark.parametrize(
    "condition,flag",
    [
        ("positive", None),
        ("one_strand", "SINGLE_STRAND_SUPPORT"),
        ("parent", "PARENT_TARGET_AFTER_FLANK_RECHECK"),
        ("shallow", "PARENT_FLANK_DEPTH_LT_MIN"),
        ("duplicate", "LOCAL_RULE_NOT_PASSED"),
    ],
)
def test_indexed_trio_review(tmp_path, condition, flag):
    inputs = tmp_path / "inputs"
    make_inputs(inputs, condition)
    event = replay(inputs, tmp_path / "output")
    assert event["delta"] == 50
    assert event["child_sequence"] == ALT
    if flag:
        assert flag in event["audit_flags"]
        assert event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    else:
        assert event["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
        assert event["flank_recheck"]["C"]["strands"] == {"forward": 2, "reverse": 1}
        assert len(event["parent_allele_coverage"]["F"]) == 1
        assert event["parent_allele_coverage"]["M"][0]["discriminating_reads"] == 12


def test_same_length_genotype_preserves_both_alleles(tmp_path):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    write_calls(inputs, "kid", "0|2:100,100")
    local = compare_locus(inputs, "kid", "chr1", 300, 400, TRID, "dad", "mom")
    assert local["transmissions"]
    for t in local["transmissions"]:
        assert {
            local["models"][t[k]] for k in ("paternal_child", "maternal_child")
        } == {"A" * 100, "T" * 100}


@pytest.mark.parametrize("bad", ["0/.:100,100", "1/2:100,100", "0/1:100", "0/1:100,."])
def test_unresolved_genotypes_do_not_publish(tmp_path, bad):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    write_calls(inputs, "kid", bad)
    with pytest.raises(ValueError, match="GT"):
        run_loci(inputs, inputs / "loci.tsv", tmp_path / "result")
    assert not (tmp_path / "result").exists()


def test_reject_mixed_events_and_bams(tmp_path):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    path, bams = prepare(inputs, tmp_path / "out")
    data = json.loads(path.read_text())
    event = process_locus(("kid", path, [0.08]))["events"][0]
    with pytest.raises(ValueError, match="sample and locus"):
        review(data, [event, dict(event, start=999)], inputs / "ref.fa", bams)
    with pytest.raises(ValueError, match="BAM mismatch"):
        review(data, [event], inputs / "ref.fa", dict(bams, F=bams["M"], M=bams["F"]))
    data["full_reads"]["M"] = []
    reviewed, _ = review(data, [event], inputs / "ref.fa", bams)
    assert "PARENT_ALLELE_COVERAGE_UNRESOLVED" in reviewed[0]["audit_flags"]
    assert assign_tiers(reviewed)[0]["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


def test_shared_sequence_is_family_specific():
    def make(sample, family):
        return dict(
            sample=sample,
            family_id=family,
            trid=TRID,
            child_sequence=ALT,
            audit_flags=[],
        )

    rows = assign_tiers([make("a", "one"), make("b", "one"), make("c", "two")])
    assert rows[0]["same_sequence_siblings"] == ["b"]
    assert rows[0]["tier"] == "REVIEW_REQUIRED"
    assert rows[2]["same_sequence_siblings"] == []


@pytest.mark.parametrize(
    "error",
    [
        "missing_father",
        "duplicate",
        "alias",
        "existing",
        "swapped",
        "same_bam",
        "missing_bam",
    ],
)
def test_reject_invalid_batch_without_touching_inputs(tmp_path, error):
    root = tmp_path / "inputs"
    make_inputs(root)
    out = tmp_path / "out"
    loci = root / "loci.tsv"
    bams = root / "bams.tsv"
    rows = [f"{s}\t{root / (s+'.bam')}\n" for s in SAMPLES.values()]
    if error == "missing_father":
        loci.write_text(loci.read_text().replace("father\t", "").replace("dad\t", ""))
    elif error == "duplicate":
        loci.write_text(loci.read_text() + loci.read_text().splitlines(True)[1])
    elif error == "alias":
        out.hardlink_to(loci)
    elif error == "existing":
        out = root
    elif error == "swapped":
        rows[1] = f"dad\t{root/'mom.bam'}\n"
        rows[2] = f"mom\t{root/'dad.bam'}\n"
    elif error == "same_bam":
        rows[1] = f"dad\t{root/'mom.bam'}\n"
    elif error == "missing_bam":
        rows.pop()
    bams.write_text("sample\tbam\n" + "".join(rows))

    def snapshot():
        return {p.name: p.read_bytes() for p in root.iterdir()}

    before = snapshot()
    with pytest.raises((ValueError, FileExistsError)):
        run_loci(root, loci, out, bams)
    assert snapshot() == before
    if error not in ("alias", "existing"):
        assert not out.exists()


def test_empty_flags_alone_cannot_promote():
    event = dict(sample="kid", family_id="parents", event_id="event", audit_flags=[])
    assert assign_tiers([event])[0]["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


def test_ambiguous_duplicate_trgt_names_are_removed(tmp_path):
    path = tmp_path / "reads.bam"
    with pysam.AlignmentFile(
        path, "wb", header={"SQ": [dict(SN="chr1", LN=1000)]}
    ) as target:
        for name in ("one", "two"):
            read = pysam.AlignedSegment()
            read.query_name = name
            read.reference_id = 0
            read.reference_start = 0
            read.query_sequence = "A" * 300
            read.cigarstring = "300M"
            read.mapping_quality = 60
            read.set_tag("TR", TRID)
            read.set_tag("FL", [10, 10])
            read.set_tag("AL", 0)
            target.write(read)
            if name == "one":
                target.write(read)
    pysam.index(str(path))
    from minisv.trio_local import read_evidence

    result = read_evidence(path, "chr1", 0, 999, TRID, {"C0.0": "A" * 280})
    assert [r["name"] for r in result] == ["two"]


def test_mismatched_interval_is_rejected(tmp_path):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    with pytest.raises(ValueError, match="interval"):
        compare_locus(inputs, "kid", "chr1", 300, 401, TRID, "dad", "mom")


def test_reference_mismatch_blocks_review(tmp_path):
    inputs = tmp_path / "inputs"
    make_inputs(inputs)
    path, _ = prepare(inputs, tmp_path / "cache")
    ref = tmp_path / "wrong.fa"
    ref.write_text(">chr1\n" + "T" * 1000 + "\n")
    pysam.faidx(str(ref))
    with pytest.raises(ValueError, match="FASTA and VCF disagree"):
        review_cache(path, ref)


def test_flags_cannot_be_cleared_to_hide_parent_support(tmp_path):
    inputs = tmp_path / "inputs"
    make_inputs(inputs, "parent")
    event = replay(inputs, tmp_path / "out")
    event["audit_flags"] = []
    assert assign_tiers([event])[0]["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--inputs", type=Path)
    args = parser.parse_args()
    if args.inputs:
        result = replay(args.inputs, args.output)
    else:
        args.output.mkdir()
        make_inputs(args.output / "inputs")
        result = replay(args.output / "inputs", args.output / "expected")
    assert result["delta"] == 50 and result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    print(result["tier"], result["delta"], result["flank_recheck"]["C"]["strands"])
