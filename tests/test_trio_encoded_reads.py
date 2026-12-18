import csv
import gzip

import pysam
import pytest

from minisv.filtercaller import parse_readids
from minisv.trio_io import extract_candidate_reads
from minisv.trio_locus import candidate_region, filter_locus
from minisv.trio_vcf import encode_info_value


@pytest.mark.parametrize("encoded", [False, True])
def test_original_qnames_survive_indexed_extraction_and_locus_review(tmp_path, encoded):
    names = (
        ["read1,read2", "literal%2Cname"] if encoded else ["read1", "literal%2Cname"]
    )
    bam = tmp_path / "reads.bam"
    with pysam.AlignmentFile(
        bam,
        "wb",
        header={"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}]},
    ) as target:
        for name in names:
            read = pysam.AlignedSegment()
            read.query_name = name
            read.reference_id, read.reference_start = 0, 100
            read.mapping_quality = 60
            read.cigartuples = [(0, 100), (1, 100), (0, 300)]
            read.query_sequence = "A" * 500
            target.write(read)
    pysam.index(str(bam))
    encoding = ";MINISV_INFO_ENCODING=percent" if encoded else ""
    values = [encode_info_value(name) for name in names] if encoded else names
    vcf = tmp_path / "candidate.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr1\t200\tencoded\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=100;"
        f"RNAMES={','.join(values)}{encoding}\n"
    )
    assert parse_readids(str(vcf)) == {"encoded": sorted(names)}
    fastq = tmp_path / "reads.fq.gz"
    stats = extract_candidate_reads(vcf, bam, fastq, threads=1)
    assert stats == dict(requested=2, found=2, missing=0, recovered_by_full_scan=0)
    with gzip.open(fastq, "rt") as source:
        assert [
            line.strip()[1:] for index, line in enumerate(source) if index % 4 == 0
        ] == names
    evidence = tmp_path / "evidence.gsv.gz"
    with gzip.open(evidence, "wt") as target:
        for name in names:
            target.write(
                f"parent\t500\t500\t{name}\t60\t+\tSVTYPE=INS;SVLEN=100;qoff_l=100;qoff_r=200\n"
            )
    output, audit = tmp_path / "filtered.vcf", tmp_path / "audit.tsv"
    filter_locus(vcf, bam, evidence, output, audit, min_count=2, flank=10)
    assert "\tencoded\t" in output.read_text()
    with audit.open() as source:
        row = next(csv.DictReader(source, delimiter="\t"))
    assert row["matching_reads"] == "2"
    assert row["matching_read_names"].split(",") == [
        encode_info_value(n) for n in sorted(names)
    ]


def test_encoded_catalog_identifier_uses_original_interval():
    fields = ["chr1", "101"]
    info = dict(TRID="chr1_100_200_repeat%3Bname", MINISV_INFO_ENCODING="percent")
    assert candidate_region(fields, info) == (100, 200)
