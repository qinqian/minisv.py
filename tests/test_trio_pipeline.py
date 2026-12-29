import csv
import json
from pathlib import Path

import pytest

from minisv.trio_pipeline import run


def test_c3_events_decode_names_and_repeat_identifiers(tmp_path):
    from minisv.trio_pipeline import c3_events

    vcf = tmp_path / "encoded.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t301\tevent\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=60;"
        "RNAMES=read%2Cone,literal%252Cname;TRID=chr1_300_400_repeat%3Bname;"
        "DELTA_BASIS=PARENT_ALLELE;MINISV_INFO_ENCODING=percent\n"
    )
    event = c3_events("kid", vcf, [])[0]
    assert event["records"][0]["names"] == ["literal%2Cname", "read,one"]
    assert event["overlapping_local_loci"] == ["chr1_300_400_repeat;name"]


def fixture_files(root):
    from tests.test_trio_review import make_inputs, prepare

    root = Path(root).resolve()
    inputs = root / "inputs"
    make_inputs(inputs)
    path, bams = prepare(inputs, root / "batch")
    local_dir = path.parent
    reference = inputs / "ref.fa"
    members = {
        role: dict(sample=sample, bam=bams[role])
        for role, sample in zip("CFM", ("kid", "dad", "mom"))
    }
    c3 = root / "c3.vcf"
    c3.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    config = dict(
        reference=str(reference),
        father=members["F"],
        mother=members["M"],
        children=[dict(members["C"], local_directory=str(local_dir), c3_vcf=str(c3))],
    )
    manifest = root / "manifest.json"
    manifest.write_text(json.dumps(config))
    return manifest, config


def test_complete_pipeline_from_generic_family_cache_and_bams(tmp_path):
    manifest, config = fixture_files(tmp_path)
    summary = run(manifest, tmp_path / "result", workers=1)
    assert summary["rule_pass_events"] == 1
    assert summary["tiers"] == {"HIGH_CONFIDENCE_CANDIDATE": 1}
    assert (
        json.loads((tmp_path / "result/status.json").read_text())["stage"] == "COMPLETE"
    )
    assert (
        len(
            (tmp_path / "result/high_confidence_candidates.jsonl")
            .read_text()
            .splitlines()
        )
        == 1
    )


def test_pipeline_rejects_cached_family_mismatch(tmp_path):
    manifest, config = fixture_files(tmp_path)
    config["father"]["sample"] = "wrong_dad"
    manifest.write_text(json.dumps(config))
    with pytest.raises(ValueError, match="sample mismatch"):
        run(manifest, tmp_path / "result", workers=1)
    assert not (tmp_path / "result").exists()


@pytest.mark.parametrize("merge_inputs", [False, True])
def test_recompute_local_and_c3_from_prepared_generic_inputs(tmp_path, merge_inputs):
    import gzip

    manifest, config = fixture_files(tmp_path)
    directory = tmp_path / "inputs"
    candidates = tmp_path / "candidates.vcf"
    candidates.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t301\tins\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=50;SUPPORT=3;TRID=chr1_300_400_demo;RNAMES=kid0,kid1,kid2\n"
    )
    gsv = tmp_path / "parents.gsv.gz"
    with gzip.open(gsv, "wt") as target:
        for i in range(3):
            strand = "-" if i % 2 else "+"
            start, end = (650, 700) if i % 2 else (350, 400)
            target.write(
                f"p\t350\t350\tkid{i}\t60\t{strand}\tSVTYPE=INS;SVLEN=50;qoff_l={start};qoff_r={end}\n"
            )
    paf = tmp_path / "parents.paf"
    paf.write_text(
        "".join(
            f"kid{i}\t1050\t0\t1050\t+\tp\t1000\t0\t1000\t1000\t1050\t60\n"
            for i in range(3)
        )
    )
    child = config["children"][0]
    child.pop("local_directory")
    child.pop("c3_vcf")
    child.update(
        candidate_vcf=str(candidates), parent_gsv=str(gsv), parent_paf=str(paf)
    )
    if merge_inputs:
        child["candidate_vcfs"] = [child.pop("candidate_vcf")]
    config["trgt_directory"] = str(directory)
    manifest.write_text(json.dumps(config))
    summary = run(manifest, tmp_path / "fresh", workers=1, recompute_local=True)
    assert summary["local_files"] == 1
    assert summary["rule_pass_events"] == 1
    assert summary["c3_representations"] == 1
    row = json.loads((tmp_path / "fresh/high_confidence_candidates.jsonl").read_text())
    assert row["delta"] == 50 and row["variant_class"] == "de_novo_SV"
    assert row["c3_event_ids"] == ["kid.C3.1"]
    assert len(row["parent_allele_coverage"]["F"]) == 1
    assert row["parent_allele_coverage"]["F"][0]["discriminating_reads"] == 12
    assert (tmp_path / "fresh/children/kid/local/chr1_300_400_demo.json").exists()


@pytest.mark.parametrize("shift", [False, True])
def test_only_identical_deletion_intervals_collapse(tmp_path, shift):
    from minisv.trio_pipeline import review_c3_only
    from tests.test_trio_c3_only import calls, fixture

    ref, bams = fixture(tmp_path)
    rows = calls()
    if shift:
        rows[1]["pos0"] += 4
        rows[1]["length"] -= 5
    config = dict(
        reference=ref,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
    )
    children = {"child": dict(sample="child", bam=bams["C"])}
    reviewed = review_c3_only(rows, config, children, 0.08, 1, tmp_path)
    assert len(reviewed) == (2 if shift else 1)
    if not shift:
        assert reviewed[0]["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert len((tmp_path / "c3_only_reviewed.jsonl").read_text().splitlines()) == len(
        reviewed
    )


def test_filtered_calls_do_not_enter_c3_and_underscores_are_preserved(tmp_path):
    from minisv.trio_pipeline import c3_events

    path = tmp_path / "calls.vcf"
    local = tmp_path / "local.json"
    local.write_text(json.dumps(dict(trid="chr_test_100_200_suffix")))
    good = "chr_test\t121\tid\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-80\n"
    path.write_text(good + good.replace("PASS", "LowQual"))
    result = c3_events("kid", path, [local])
    assert result[0]["overlapping_local_loci"] == ["chr_test_100_200_suffix"]
    assert result[0]["record_ids"] == ["id"]


def test_cache_provenance_and_recompute_requirements(tmp_path):
    manifest, _ = fixture_files(tmp_path)
    path = next((tmp_path / "batch/local").glob("*.json"))
    data = json.loads(path.read_text())
    data["source_bams"] = {"C": "other.bam"}
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Cached BAM mismatch"):
        run(manifest, tmp_path / "wrong", workers=1)
    with pytest.raises(ValueError, match="Recomputing"):
        run(manifest, tmp_path / "new", workers=1, recompute_local=True)


def test_no_repeat_loci_can_finish_without_a_local_cache(tmp_path):
    manifest, config = fixture_files(tmp_path)
    child = config["children"][0]
    child.pop("local_directory")
    child["candidate_vcf"] = child["c3_vcf"]
    config["trgt_directory"] = str(tmp_path)
    manifest.write_text(json.dumps(config))
    result = run(manifest, tmp_path / "empty", workers=1)
    assert result["local_files"] == 0
    assert result["rule_pass_events"] == 0


@pytest.mark.parametrize("partial", [True, False])
def test_parent_genotype_gate_in_final_outputs(tmp_path, partial):
    from tests.test_trio_parent_genotypes import REASON, indexed_trio

    inputs = tmp_path / "inputs"
    inputs.mkdir()
    gt = "1/.:100" if partial else "1/1:100,100"
    local, ref, bams = indexed_trio(inputs, gt)
    local["source_bams"] = bams
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / (local["trid"] + ".json")).write_text(json.dumps(local))
    c3 = tmp_path / "c3.vcf"
    c3.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    manifest = tmp_path / "manifest.json"
    config = dict(
        reference=ref,
        father=dict(sample="F", bam=bams["F"]),
        mother=dict(sample="M", bam=bams["M"]),
        children=[
            dict(sample="C", bam=bams["C"], local_directory=str(cache), c3_vcf=str(c3))
        ],
    )
    manifest.write_text(json.dumps(config))
    out = tmp_path / "out"
    summary = run(manifest, out, workers=1)
    assert summary["rule_pass_events"] == int(not partial)
    high = (out / "high_confidence_candidates.jsonl").read_text()
    review = (out / "review_required.jsonl").read_text()
    if partial:
        assert not high
        assert json.loads(review)["audit_flags"] == [REASON]
        assert not (out / "discovery/rule_pass_08.jsonl").read_text()
    else:
        assert not review
        assert json.loads(high)["delta"] == 60


@pytest.mark.parametrize("weak_parent", [None, "dad", "mom"])
def test_f03_origin_review_reaches_family_output(tmp_path, weak_parent):
    import pysam
    from click.testing import CliRunner

    from minisv.denovo_cli import cli
    from tests.test_trio_origin_review import ROUTE, fixture
    from tests.test_trio_review import prepare

    path, ref = fixture(tmp_path)
    if weak_parent:
        # All but one spanning molecule report the same parental haplotype.
        bam = ref.parent / f"{weak_parent}.bam"
        with pysam.AlignmentFile(bam) as source:
            header, reads = source.header, list(source)
        with pysam.AlignmentFile(bam, "wb", header=header) as target:
            for i, read in enumerate(reads):
                read.set_tag("HP", 2 if i == 0 else 1)
                target.write(read)
        pysam.index(str(bam))
        path, _ = prepare(ref.parent, tmp_path / "rechecked")
    data = json.loads(path.read_text())
    c3 = tmp_path / "empty.vcf"
    c3.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    members = {
        r: dict(sample=data["family"][r]["sample"], bam=bam)
        for r, bam in data["source_bams"].items()
    }
    config = dict(
        reference=str(ref),
        father=members["F"],
        mother=members["M"],
        children=[dict(members["C"], local_directory=str(path.parent), c3_vcf=str(c3))],
    )
    manifest = tmp_path / "family.json"
    manifest.write_text(json.dumps(config))
    out = tmp_path / "result"
    summary = run(manifest, out, workers=1)
    assert summary["origin_promotions"] == (0 if weak_parent else 1)
    assert json.loads((out / "summary.json").read_text()) == summary
    source = out / "all_reviewed.jsonl"
    row = json.loads(source.read_text())
    assert row["origin_ambiguous"]
    assert row == json.loads((out / "origin_review.jsonl").read_text())
    high = (out / "high_confidence_candidates.jsonl").read_text()
    review = (out / "review_required.jsonl").read_text()
    if weak_parent:
        assert not high and json.loads(review) == row
        assert row["tier"] == "REVIEW_REQUIRED" and "evidence_route" not in row
        assert row["origin_review"]["status"] == "HELD"
        role = "F" if weak_parent == "dad" else "M"
        for window in ("core", "flank"):
            phase = row["origin_review"]["parent_phase"][role][window]
            assert phase["100"] == {"1": 11, "2": 1}
    else:
        assert not review and json.loads(high) == row
        assert row["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
        assert row["evidence_route"] == ROUTE
    tsv = tmp_path / "events.tsv"
    result = CliRunner().invoke(cli, ["export", "-i", str(source), "-o", str(tsv)])
    assert result.exit_code == 0, result.output
    with tsv.open(newline="") as stream:
        [exported] = csv.DictReader(stream, delimiter="\t")
    assert exported["event_id"] == row["event_id"]
    assert exported["tier"] == row["tier"]
    assert exported["evidence_route"] == row.get("evidence_route", "")


@pytest.mark.parametrize("linked", [True, False])
def test_f05_receives_f03_links(tmp_path, linked):
    from minisv.trio_pipeline import review_c3_only
    from tests.test_trio_repeat_review import repeat_job

    job, local = repeat_job(tmp_path, length=34)
    call, ref, bams, haps = job[:4]
    config = dict(
        reference=ref,
        minimum_variant_length=30,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
        parent_haplotype_alignments=haps,
    )
    children = {"child": dict(sample="child", bam=bams["C"])}
    [event] = review_c3_only(
        [call], config, children, 0.08, 1, tmp_path, [local] if linked else []
    )
    assert event["repeat_review"]["status"] == ("RESCUED" if linked else "HELD")
    assert (event["tier"] == "HIGH_CONFIDENCE_CANDIDATE") == linked
    if not linked:
        assert "POSSIBLE_LOCAL_DUPLICATE" in event["audit_flags"]


def test_cache_must_match_current_parental_genotypes(tmp_path):
    from tests.test_trio_review import write_calls

    manifest, _ = fixture_files(tmp_path)
    write_calls(tmp_path / "inputs", "dad", "0/.:100")
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="TRGT models changed"):
        run(manifest, out, workers=1)
    assert json.loads((out / "status.json").read_text())["stage"] == "FAILED"
    assert not (out / "high_confidence_candidates.jsonl").exists()


@pytest.mark.parametrize(
    "problem", ["empty_cache", "alias", "missing_index", "too_short", "old_fallback"]
)
def test_invalid_family_inputs_are_rejected(tmp_path, problem):
    manifest, config = fixture_files(tmp_path)
    if problem == "empty_cache":
        config["children"][0]["local_directory"] = str(tmp_path / "missing")
    elif problem == "alias":
        alias = tmp_path / "alias.bam"
        alias.hardlink_to(config["father"]["bam"])
        config["mother"]["bam"] = str(alias)
    elif problem == "missing_index":
        (tmp_path / "inputs/ref.fa.fai").unlink()
    elif problem == "too_short":
        config["minimum_variant_length"] = 29
    else:
        config["parent_readability_policy"] = "marker_assisted"
    manifest.write_text(json.dumps(config))
    with pytest.raises(ValueError):
        run(manifest, tmp_path / "out", workers=1)
    assert not (tmp_path / "out").exists()
    if problem == "missing_index":
        assert not (tmp_path / "inputs/ref.fa.fai").exists()


if __name__ == "__main__":
    import sys

    root = Path(sys.argv[1])
    root.mkdir()
    fixture_files(root)
