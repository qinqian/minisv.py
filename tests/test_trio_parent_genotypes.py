"""Indexed regression for incomplete parental calls in local trio review."""

import json

import pysam
import pytest

from minisv.trio_finalize import incomplete_parents, process_locus, run
from minisv.trio_local import compare_locus, full_read_evidence
from minisv.trio_review import assign_tiers, review

TRID = "chr1_300_400_repeat"
REASON = "INCOMPLETE_PARENT_GENOTYPE"


def indexed_trio(root, father="1/1:100,100", mother="1/1:100,100"):
    ref = root / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 300 + "C" * 100 + "A" * 600 + "\n")
    pysam.faidx(str(ref))
    bams = {}
    for role, call, seq in [
        ("F", father, "A" * 100),
        ("M", mother, "G" * 100),
        ("C", "1/2:160,100", "A" * 160),
    ]:
        vcf = root / f"{role}.sorted.vcf"
        alt = "A" + seq
        if role == "C":
            alt += ",A" + "G" * 100
        vcf.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
            '##INFO=<ID=TRID,Number=1,Type=String,Description="Locus">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=AL,Number=.,Type=Integer,Description="Lengths">\n'
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{role}\n"
            f"chr1\t300\t.\tA{'C'*100}\t{alt}\t.\tPASS\tTRID={TRID}\tGT:AL\t{call}\n"
        )
        pysam.tabix_index(str(vcf), preset="vcf")
        header = {"SQ": [dict(SN="chr1", LN=1000)], "RG": [dict(ID="rg", SM=role)]}
        for trimmed in (True, False):
            path = root / (role + (".spanning.sorted.bam" if trimmed else ".bam"))
            flank = 20 if trimmed else 300
            right = 20 if trimmed else 600
            with pysam.AlignmentFile(path, "wb", header=header) as target:
                for i in range(4 if role == "C" else 10):
                    read = pysam.AlignedSegment()
                    read.query_name = f"{role}{i}"
                    read.reference_id = 0
                    read.reference_start = 300 - flank
                    read.flag = 0 if trimmed else 16 * (i % 2)
                    read.mapping_quality = 60
                    read.query_sequence = "A" * flank + seq + "A" * right
                    read.cigarstring = (
                        f"{flank+50}M60I{right+50}M"
                        if role == "C"
                        else f"{flank+100+right}M"
                    )
                    read.set_tag("RG", "rg")
                    if trimmed:
                        read.set_tag("TR", TRID)
                        read.set_tag("FL", [20, 20])
                    target.write(read)
            pysam.index(str(path))
        bams[role] = str(path)
    local = compare_locus(root, "C", "chr1", 300, 400, TRID, "F", "M")
    local["full_reads"] = {
        role: full_read_evidence(bam, "chr1", 300, 400, local["models"])
        for role, bam in bams.items()
    }
    return local, str(ref), bams


def finalize(root, local):
    path = root / "locus.json"
    path.write_text(json.dumps(local))
    return process_locus(("C", str(path), [0.05, 0.06, 0.08]))


@pytest.mark.parametrize(
    "father,mother,missing",
    [
        ("1/.:100", "1/1:100,100", ["F"]),
        ("1/1:100,100", "./1:.,100", ["M"]),
        ("1/.:100,100", "1/.:100", ["F", "M"]),
        ("1/1:100", "1/1:100,100", ["F"]),
        ("1:100", "1/1:100,100", ["F"]),
        ("1/1:100,101", "1/1:100,100", ["F"]),
        ("1/1:100,100", "1/1:100,100", []),
    ],
)
def test_indexed_parent_genotype_gate(tmp_path, father, mother, missing):
    local, ref, bams = indexed_trio(tmp_path, father, mother)
    [event] = finalize(tmp_path, local)["events"]
    assert event["delta"] == 60
    for result in event["evidence"].values():
        assert result["depth"] == {"F": 10, "M": 10, "C": 4}
        assert result["status"] == ("REVIEW" if missing else "RULE_PASS")
        assert result["reasons"] == ([REASON] if missing else [])
    reviewed, _ = review(local, [event], ref, bams)
    [row] = assign_tiers(reviewed)
    assert row["flank_recheck"]["C"]["strands"] == {"forward": 2, "reverse": 2}
    assert row["audit_flags"] == ([REASON] if missing else [])
    assert row["local_recheck"]["incomplete_parents"] == missing
    if missing:
        assert row["tier"] == "REVIEW_REQUIRED"
        row["audit_flags"] = []
        assert assign_tiers([row])[0]["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    else:
        assert row["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
        for role in "FM":
            [coverage] = row["parent_allele_coverage"][role]
            assert coverage["models"] == [role + "0.0", role + "1.0"]
            assert coverage["discriminating_reads"] == 10


def test_no_parent_call_reports_locus_without_inventing_transmission(tmp_path):
    local, _, _ = indexed_trio(tmp_path, "./.:.")
    result = finalize(tmp_path, local)
    assert result["events"] == []
    assert result["warning"] == REASON


@pytest.mark.parametrize(
    "change", ["partial", "missing_gt", "missing_slot", "wrong_sequence"]
)
def test_recheck_does_not_trust_stale_rule_pass(tmp_path, change):
    local, ref, bams = indexed_trio(tmp_path)
    [event] = finalize(tmp_path, local)["events"]
    assert event["evidence"]["0.08"]["status"] == "RULE_PASS"
    parent = local["family"]["F"]
    if change == "partial":
        parent["gt"][1] = None
    elif change == "missing_gt":
        del parent["gt"]
    elif change == "missing_slot":
        del local["models"]["M1.0"]
        for reads in local["full_reads"].values():
            for read in reads:
                del read["distances"]["M1.0"]
    else:
        parent["alleles"][1]["sequences"] = ["T" * 100]
    reviewed, _ = review(local, [event], ref, bams)
    [row] = assign_tiers(reviewed)
    assert REASON in row["audit_flags"]
    assert row["tier"] == "REVIEW_REQUIRED"


def test_same_length_parent_requires_all_sequence_models(tmp_path):
    local, _, _ = indexed_trio(tmp_path)
    parent = local["family"]["F"]
    parent["gt"] = [0, 1]
    assert incomplete_parents(local) == ["F"]
    for i in range(2):
        parent["alleles"][i]["sequences"].append("C" * 100)
        local["models"][f"F{i}.1"] = "C" * 100
    assert incomplete_parents(local) == []
    del local["models"]["F1.1"]
    assert incomplete_parents(local) == ["F"]


def test_mixed_batch_separates_review_from_pass(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    for label, gt in [
        ("partial", "1/.:100"),
        ("complete", "1/1:100,100"),
        ("missing", "./.:."),
    ]:
        root = tmp_path / label
        root.mkdir()
        local, _, _ = indexed_trio(root, gt)
        local["trid"] = "chr1_300_400_" + label
        (cache / f"{label}.json").write_text(json.dumps(local))
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps({"samples": [{"sample": "C", "local_directory": str(cache)}]})
    )
    out = tmp_path / "out"
    run(manifest, out, rates=[0.08], workers=1)
    assert len((out / "all_local_events.jsonl").read_text().splitlines()) == 2
    assert json.loads((out / "rule_pass_08.jsonl").read_text())["trid"].endswith(
        "_complete"
    )
    [warning] = json.loads((out / "provenance.json").read_text())["warnings"]
    assert warning["warning"] == REASON
