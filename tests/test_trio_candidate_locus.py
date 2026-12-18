"""Reproduce the indexed TRGT-to-locus example with synthetic data only."""

import argparse
import csv
import gzip
import json
from pathlib import Path

import pysam

from minisv.filtercaller import parse_readids
from minisv.trio_io import extract_candidate_reads
from minisv.trio_locus import filter_locus
from minisv.trio_prepare import prepare_candidates
from tests.test_trio_candidate_inputs import trgt_inputs, vcf_rows, write_caller


def make_inputs(folder):
    folder.mkdir()
    trid = "chr1_300_400_demo"
    (folder / "signal.tsv").write_text(
        "chrom\tstart\tend\ttrid\tdenovo_status\tindex\tchild_AL\tfather_AL\t"
        "mother_AL\tallele_origin\tmean_diff_father\n"
        f"chr1\t300\t400\t{trid}\tY:+\t0\t172,100\t100,124\t100,112\tF:1\t49\n"
    )
    # Same molecules and length, but at a second, fully spanned position.
    (folder / "caller.vcf").write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=2000>\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length change">\n'
        '##INFO=<ID=RNAMES,Number=.,Type=String,Description="Read names">\n'
        '##ALT=<ID=INS,Description="Insertion">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t801\toffsite\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=72;RNAMES=r1,r2,r3\n"
    )
    header = {"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
    names = ("r1", "r2", "r3")
    for filename in ("kid.spanning.sorted.bam", "kid.bam"):
        path = folder / filename
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for name in (*names, "other-allele"):
                read = pysam.AlignedSegment()
                read.query_name = name
                read.reference_id, read.reference_start = 0, 100
                read.mapping_quality = 60
                alt = name in names
                read.cigarstring = "250M72I650M" if alt else "900M"
                read.query_sequence = "A" * 250 + ("C" * 72 if alt else "") + "A" * 650
                if filename == "kid.spanning.sorted.bam":
                    read.set_tag("TR", trid)
                    read.set_tag("AL", 0 if alt else 1)
                out.write(read)
        pysam.index(str(path))
    # Precomputed offsets stand in for read-to-parent alignment and SV calling.
    with gzip.open(folder / "parent.gsv.gz", "wt") as out:
        for name in names:
            out.write(
                f"parent\t350\t350\t{name}\t60\t+\t"
                "SVTYPE=INS;SVLEN=72;qoff_l=250;qoff_r=322\n"
            )
    boundary = folder / "boundaries"
    boundary.mkdir()
    trgt_inputs(boundary)
    write_caller(boundary / "caller.vcf")


def run_example(inputs, output):
    output.mkdir()
    child = dict(
        sample="kid",
        trgt_signal=inputs / "signal.tsv",
        candidate_vcf=inputs / "caller.vcf",
    )
    vcf = prepare_candidates(child, {"trgt_directory": inputs}, output)
    bam = inputs / "kid.bam"
    fastq = output / "reads.fq.gz"
    stats = extract_candidate_reads(vcf, bam, fastq, threads=1)
    audit = output / "locus.tsv"
    passed = output / "passed.vcf"
    filter_locus(vcf, bam, inputs / "parent.gsv.gz", passed, audit)

    hypothesis = json.loads((output / "allele_audit.jsonl").read_text())
    assert hypothesis["delta"] == 72
    assert hypothesis["reads"] == 3
    assert "PARENT_ALLELE=F:1;" in passed.read_text()
    assert stats == dict(requested=3, found=3, missing=0, recovered_by_full_scan=0)
    with pysam.FastxFile(str(fastq)) as reads:
        molecules = [(r.name, len(r.sequence)) for r in reads]
    assert sorted(molecules) == [("r1", 972), ("r2", 972), ("r3", 972)]
    with audit.open() as source:
        rows = list(csv.DictReader(source, delimiter="\t"))
    assert [
        (r["projectable_reads"], r["matching_reads"], r["status"]) for r in rows
    ] == [
        ("3", "3", "PASS_LOCUS_EVIDENCE"),
        ("3", "0", "FAIL_INSUFFICIENT_LOCUS_EVIDENCE"),
    ]
    assert rows[1]["id"].endswith(".offsite")
    assert parse_readids(str(passed)) == {rows[0]["id"]: ["r1", "r2", "r3"]}

    # Replay the same indexed inputs used by the threshold regression test.
    boundary = inputs / "boundaries"
    child.update(
        trgt_signal=boundary / "signal.tsv", candidate_vcf=boundary / "caller.vcf"
    )
    for minimum, expected in [(30, [30, -30, 60]), (31, [60]), (50, [60])]:
        stage = output / f"min-{minimum}"
        stage.mkdir()
        config = dict(trgt_directory=boundary, minimum_variant_length=minimum)
        rows = vcf_rows(prepare_candidates(child, config, stage))
        lengths = [int(row[7].split("SVLEN=")[1].split(";")[0]) for row in rows]
        assert lengths == expected


def generate_example(folder):
    make_inputs(folder / "inputs")
    run_example(folder / "inputs", folder / "expected")


def test_indexed_candidate_to_locus(tmp_path):
    generate_example(tmp_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path, help="New directory to create")
    parser.add_argument("--inputs", type=Path, help="Replay existing example inputs")
    args = parser.parse_args()
    if args.inputs:
        run_example(args.inputs, args.destination)
    else:
        args.destination.mkdir()
        generate_example(args.destination)
    print(
        "Verified F:1 (+72 bp), 3 local vs 0 off-site matches and 30/31/50 bp filters."
    )
