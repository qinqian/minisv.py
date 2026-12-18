"""F02 must reject file aliases before opening any output for writing."""

import pysam
import pytest

from minisv.trio_io import combine_parents, extract_candidate_reads
from minisv.trio_locus import filter_locus
from tests.test_trio_candidate_locus import make_inputs


def alias(path, target, kind):
    if kind == "direct":
        return target
    if kind == "symlink":
        path.symlink_to(target)
    else:
        path.hardlink_to(target)
    return path


def snapshot(folder):
    return {p.name: p.read_bytes() for p in folder.iterdir() if p.is_file()}


@pytest.fixture
def inputs(tmp_path):
    folder = tmp_path / "inputs"
    make_inputs(folder)
    (folder / "parent.paf").write_text(
        "r1\t972\t0\t972\t+\tp\t900\t0\t900\t900\t972\t60\n"
    )
    return folder


@pytest.mark.parametrize("kind", ["direct", "symlink", "hardlink"])
@pytest.mark.parametrize("name", ["caller.vcf", "kid.bam", "kid.bam.bai"])
def test_fastq_cannot_overwrite_inputs(inputs, name, kind):
    output = alias(inputs / "reads.fq.gz", inputs / name, kind)
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        extract_candidate_reads(inputs / "caller.vcf", inputs / "kid.bam", output, 1)
    assert snapshot(inputs) == before


@pytest.mark.parametrize(
    "target", ["caller.vcf", "kid.bam", "kid.bam.bai", "reads.fq.gz"]
)
def test_extraction_summary_checked_before_fastq_write(inputs, target):
    output = inputs / "reads.fq.gz"
    output.write_bytes(b"existing FASTQ")
    (inputs / "extraction.json").hardlink_to(inputs / target)
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        extract_candidate_reads(inputs / "caller.vcf", inputs / "kid.bam", output, 1)
    assert snapshot(inputs) == before


def test_fastq_cannot_use_implicit_summary_path(inputs):
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        extract_candidate_reads(
            inputs / "caller.vcf", inputs / "kid.bam", inputs / "extraction.json", 1
        )
    assert snapshot(inputs) == before


@pytest.mark.parametrize("index", ["kid.bai", "kid.bam.csi", "kid.csi"])
def test_alternate_index_paths_are_protected(inputs, index):
    bam = inputs / "kid.bam"
    vcf = inputs / "caller.vcf"
    target = inputs / index
    bai = inputs / "kid.bam.bai"
    if index.endswith(".csi"):
        pysam.index("-c", "-o", str(target), str(bam))
        bai.unlink()
    else:
        bai.rename(target)
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        extract_candidate_reads(vcf, bam, target, 1)
    with pytest.raises(ValueError, match="collision"):
        filter_locus(vcf, bam, inputs / "parent.gsv.gz", inputs / "out.vcf", target)
    assert snapshot(inputs) == before


@pytest.mark.parametrize("destination", ["output", "audit"])
@pytest.mark.parametrize(
    "name", ["caller.vcf", "kid.bam", "kid.bam.bai", "parent.gsv.gz", "parent.paf"]
)
def test_locus_outputs_cannot_alias_inputs(inputs, destination, name):
    paths = {"output": inputs / "out.vcf", "audit": inputs / "audit.tsv"}
    for key, path in paths.items():
        if key == destination:
            path.hardlink_to(inputs / name)
        else:
            path.write_bytes(b"previous result")
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        filter_locus(
            inputs / "caller.vcf",
            inputs / "kid.bam",
            inputs / "parent.gsv.gz",
            paf=inputs / "parent.paf",
            **paths,
        )
    assert snapshot(inputs) == before


@pytest.mark.parametrize("kind", ["direct", "symlink", "hardlink"])
def test_locus_outputs_must_be_distinct(inputs, kind):
    output = inputs / "out.vcf"
    output.write_bytes(b"previous result")
    audit = alias(inputs / "audit.tsv", output, kind)
    before = snapshot(inputs)
    with pytest.raises(ValueError, match="collision"):
        filter_locus(
            inputs / "caller.vcf",
            inputs / "kid.bam",
            inputs / "parent.gsv.gz",
            output,
            audit,
        )
    assert snapshot(inputs) == before


@pytest.fixture
def haps(tmp_path):
    haps = [tmp_path / f"hap{i}.fa" for i in range(4)]
    for i, path in enumerate(haps):
        path.write_text(f">contig{i}\nACGT\n")
    return haps


def test_combined_fasta_preserves_parent_and_haplotype_names(tmp_path, haps):
    output = tmp_path / "parents.fa"
    combine_parents(haps, "father", "mother", output)
    assert output.read_text() == (
        ">father.hap1.contig0\nACGT\n>father.hap2.contig1\nACGT\n"
        ">mother.hap1.contig2\nACGT\n>mother.hap2.contig3\nACGT\n"
    )


@pytest.mark.parametrize("kind", ["direct", "symlink", "hardlink"])
@pytest.mark.parametrize("index", range(4))
def test_combined_fasta_cannot_overwrite_any_haplotype(tmp_path, haps, kind, index):
    output = alias(tmp_path / "parents.fa", haps[index], kind)
    before = snapshot(tmp_path)
    with pytest.raises(ValueError, match="collision"):
        combine_parents(haps, "father", "mother", output)
    assert snapshot(tmp_path) == before
