"""Regression tests using a complete single-child manifest and indexed BAMs."""
import csv
import json

import pysam
import pytest
from click.testing import CliRunner

from minisv.denovo_cli import export_events
from minisv.trio_local import full_read_evidence
from minisv.trio_pipeline import _reaches_locus, run
from minisv.trio_site_report import report
from minisv.trio_types import normalize_record
from tests.test_trio_multipath import insertion_case

MOTIF = "TGTCTAACGCAATCGTATCC"


def family(root, *, cut=7000, motif=None):
    job, cat = insertion_case(root, motif=motif)
    call, ref, bams, paths = job[:4]
    with pysam.FastaFile(ref) as fa:
        anchor = fa.fetch("chr1", cut - 1, cut)
    ins = call["alt"][1:]
    shift = (cut - 7000) % len(ins)
    alt = anchor + ins[shift:] + ins[:shift]
    vcf = root / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr1\t{cut}\tins1\t{anchor}\t{alt}\t.\tPASS\tSVTYPE=INS;SVLEN=60;SUPPORT=6;RNAMES=C0,C1,C2,C3,C4,C5\n"
    )
    cfg = dict(
        reference=ref,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
        children=[dict(sample="child", bam=bams["C"], c3_vcf=str(vcf))],
        parent_haplotype_alignments=paths,
        multipath_catalog=str(cat),
    )
    return cfg, vcf, bams


def cache(root, start, bams):
    ref = MOTIF * ((7080 - start) // 20)
    maternal = ref[:-15] + "G" * 10 + ref[-5:]
    sequences = dict(
        C=[ref + MOTIF * 3, maternal], F=[ref, ref], M=[maternal, maternal]
    )
    models = {
        f"{role}{i}.0": s
        for role, seqs in sequences.items()
        for i, s in enumerate(seqs)
    }
    family = {
        role: dict(
            sample=name,
            gt=[0, 1] if role == "C" else [0, 0],
            alleles=[
                dict(index=i, length=len(s), sequences=[s])
                for i, s in enumerate(sequences[role])
            ],
        )
        for role, name in zip("CFM", ["child", "dad", "mom"])
    }
    data = dict(
        child="child",
        chrom="chr1",
        start=start,
        end=7080,
        trid="expansion",
        family=family,
        models=models,
        source_bams=bams,
        transmissions=[
            dict(
                paternal_child="C0.0",
                maternal_child="C1.0",
                father="F0.0",
                mother="M0.0",
                total_edit_distance=60,
            )
        ],
        full_reads={
            r: full_read_evidence(
                b, "chr1", start, 7080, models, sample=family[r]["sample"]
            )
            for r, b in bams.items()
        },
    )
    path = root / "local"
    path.mkdir()
    (path / "expansion.json").write_text(json.dumps(data))
    return str(path)


def run_family(root, cfg):
    manifest = root / "family.json"
    manifest.write_text(json.dumps(cfg))
    out = root / "out"
    run(manifest, out, workers=1)
    hc = out / "high_confidence_candidates.jsonl"
    tsv = out / "hc.tsv"
    result = CliRunner().invoke(export_events, ["-i", str(hc), "-o", str(tsv)])
    assert result.exit_code == 0, result.output
    rows = [json.loads(r) for r in hc.read_text().splitlines()]
    with pysam.FastaFile(cfg["reference"]) as fa:
        sites = list(report(rows, fa, "family"))
    with tsv.open() as stream:
        exported = list(csv.DictReader(stream, delimiter="\t"))
    assert (len(rows), len(exported), len(sites)) == (1, 1, 1)
    assert exported[0]["event_id"] == rows[0]["event_id"]
    return rows[0]


@pytest.mark.parametrize(
    "start,cut", [(7000, 7000), (7020, 7000), (7000, 7030), (7000, 7080), (None, 7000)]
)
def test_repeat_cut_through_export(tmp_path, start, cut):
    cfg, _, bams = family(tmp_path, cut=cut, motif=MOTIF)
    if start is not None:
        cfg["children"][0]["local_directory"] = cache(tmp_path, start, bams)
    row = run_family(tmp_path, cfg)
    assert row["basis"] == ("REFERENCE" if start is None else "PARENT_ALLELE")


@pytest.mark.parametrize("source", ["candidate_vcf", "c3_vcf"])
@pytest.mark.parametrize(
    "bad", ["SVLEN=-120", "RNAMES=C0", "SVTYPE=DEL", "SUPPORT=1", None]
)
def test_info_before_normalization(tmp_path, source, bad):
    cfg, vcf, _ = family(tmp_path)
    if source == "candidate_vcf":
        candidate = tmp_path / "candidate.vcf"
        candidate.write_bytes(vcf.read_bytes())
        cfg["children"][0][source] = str(candidate)
        vcf = candidate
    if bad is None:
        assert run_family(tmp_path, cfg)["basis"] == "REFERENCE"
        return
    vcf.write_text(vcf.read_text().replace("SVTYPE=INS", bad + ";SVTYPE=INS"))
    with pytest.raises(ValueError, match=rf"{vcf.name}.*ins1.*duplicate INFO"):
        run_family(tmp_path, cfg)
    assert not (tmp_path / "out/high_confidence_candidates.jsonl").exists()


@pytest.mark.parametrize("info", ["FLAG;FLAG", "FLAG;FLAG=ok", "SVLEN=60;SVLEN=60"])
def test_flag_and_value_keys_share_one_namespace(info):
    row = ["chr1", "42", "ev", "A", "AT", ".", "PASS", info]
    with pytest.raises(ValueError, match="record ev: duplicate INFO"):
        normalize_record(row)


def test_long_rotations_in_both_directions(tmp_path):
    # The motif period does not divide the FASTA read chunk size.
    ref = tmp_path / "repeat.fa"
    ref.write_text(">chr1\nT" + "ACG" * 4000 + "T\n")
    pysam.faidx(str(ref))
    row = dict(chrom="chr1", pos0=5998, ref="ACG", alt="ACG" * 21)
    with pysam.FastaFile(str(ref)) as fa:
        assert _reaches_locus(row, [(1, 2)], fa)
        assert _reaches_locus(row, [(12001, 12002)], fa)
        assert _reaches_locus(row, [(6001, 6002)], fa)
        assert not _reaches_locus(row, [], fa)
        broken = dict(row, alt="ACG" + "ATG" * 20)
        assert not _reaches_locus(broken, [(1, 2), (12001, 12002)], fa)
