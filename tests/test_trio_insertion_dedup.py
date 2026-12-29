import csv
import json
from copy import deepcopy

import pytest
from click.testing import CliRunner

from minisv.denovo_cli import cli
from minisv.trio_pipeline import review_c3_only, run
from tests.test_trio_insertion import fixture
from tests.test_trio_repeat_review import repeat_job


def config_for(job, minimum=30):
    _, ref, bams, haps = job[:4]
    return dict(
        reference=ref,
        minimum_variant_length=minimum,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
        children=[dict(sample="child", bam=bams["C"])],
        parent_haplotype_alignments=haps,
    )


def read(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


@pytest.mark.parametrize("length,reverse", [(30, False), (49, True), (50, False)])
def test_same_insertion_counts_once_through_export(tmp_path, length, reverse):
    job = fixture(tmp_path, length=length)
    call = job[0]
    config = config_for(job, minimum=30 if length < 50 else 50)
    vcf = tmp_path / "calls.vcf"
    config["children"][0]["c3_vcf"] = str(vcf)
    header = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    first = (
        f"chr1\t401\ta\t{call['ref']}\t{call['alt']}\t.\tPASS\t"
        f"SVTYPE=INS;SVLEN={length};RNAMES=C0,C1,C2\n"
    )
    second = (
        f"chr1\t401\tb\t{call['ref'].lower()}\t{call['alt'].lower()}\t.\t.\t"
        f"SVTYPE=INS;SVLEN=+{length};RNAMES=C1,C2,C3\n"
    )
    # A filtered copy must not enter the audit or count as a supporting caller.
    filtered = first.replace("\ta\t", "\tc\t").replace("PASS", "LowQual")
    vcf.write_text(header + (second + first if reverse else first + second) + filtered)
    path = tmp_path / "family.json"
    path.write_text(json.dumps(config))
    out = tmp_path / "result"
    summary = run(path, out, workers=2)
    assert summary["c3_representations"] == 2
    assert summary["c3_only_reviewed"] == 1
    assert summary["tiers"] == {"HIGH_CONFIDENCE_CANDIDATE": 1}
    assert summary["per_sample"]["child"] == summary["tiers"]
    [event] = read(out / "all_reviewed.jsonl")
    assert event["c3_record_ids"] == ["a", "b"]
    assert event["c3_event_ids"] == ["child.C3.1", "child.C3.2"]
    assert event["flank_recheck"]["C"]["specific"] == 6
    assert event["variant_class"] == ("de_novo_indel" if length < 50 else "de_novo_SV")
    assert read(out / "high_confidence_candidates.jsonl") == [event]
    assert read(out / "c3_only_reviewed.jsonl") == [event]
    dest = tmp_path / "export.tsv"
    result = CliRunner().invoke(
        cli, ["export", "-i", str(out / "all_reviewed.jsonl"), "-o", str(dest)]
    )
    assert result.exit_code == 0, result.output
    with dest.open(newline="") as stream:
        [row] = csv.DictReader(stream, delimiter="\t")
    assert (row["event_id"], row["tier"]) == (event["event_id"], event["tier"])


def review_rows(tmp_path, job, rows, local=()):
    config = config_for(job)
    children = {c["sample"]: c for c in config["children"]}
    original = deepcopy(rows)
    events = review_c3_only(rows, config, children, 0.08, 1, tmp_path, local)
    assert rows == original
    return events


@pytest.mark.parametrize("reverse", [False, True])
def test_conflicting_parental_evidence_is_not_lost(tmp_path, reverse):
    job = fixture(tmp_path)
    first = dict(job[0], event_id="a")
    veto = dict(first, event_id="b", audit_flags=["PARENT_TARGET_AFTER_FLANK_RECHECK"])
    rows = [veto, first] if reverse else [first, veto]
    [event] = review_rows(tmp_path, job, rows)
    assert event["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    assert event["c3_event_ids"] == ["a", "b"]
    assert event["c3_record_ids"] == ["caller"]
    assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in event["audit_flags"]
    assert "C3_REPRESENTATION_CONFLICT" in event["audit_flags"]
    assert len(event["representation_reviews"]) == 2


@pytest.mark.parametrize("case", ["match", "split", "conflict"])
def test_repeat_support_is_not_pooled_across_representations(tmp_path, case):
    job, local = repeat_job(tmp_path, length=34)
    local["trid"] = "repeat"
    first = dict(
        job[0],
        event_id="a",
        overlapping_local_loci=["repeat"],
        records=[dict(names=["C0"] if case == "split" else ["C0", "C1"])],
    )
    second = dict(
        first,
        event_id="b",
        alt=first["alt"].lower(),
        records=[dict(names=["C2", "C3"] if case == "match" else ["C2"])],
    )
    [event] = review_rows(tmp_path, job, [first, second], [local])
    assert event["c3_event_ids"] == ["a", "b"]
    if case == "match":
        assert event["evidence_route"] == "REPEAT_AWARE_RESCUE"
        assert event["repeat_review"]["shared"] == 6
    else:
        assert event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
        assert event["repeat_review"]["status"] == "HELD"
        assert "evidence_route" not in event
        assert "POSSIBLE_LOCAL_DUPLICATE" in event["audit_flags"]


def test_nearby_and_different_insertions_stay_separate(tmp_path):
    job = fixture(tmp_path)
    call = dict(job[0], event_id="first")
    alt = call["alt"]
    other = alt[:-1] + ("A" if alt[-1] != "A" else "G")
    rows = [
        call,
        dict(call, event_id="second", alt=other),
        dict(call, event_id="shift", pos0=401),
        dict(call, event_id="parent", basis="PARENT_ALLELE"),
        dict(call, event_id="below", length=29, alt=alt[:30]),
    ]
    events = review_rows(tmp_path, job, rows)
    assert len({e["event_id"] for e in events}) == len(events) == 3
    assert {tuple(e["c3_event_ids"]) for e in events} == {
        ("first",),
        ("second",),
        ("shift",),
    }


def test_symbolic_and_wrong_anchor_do_not_overwrite_valid_allele(tmp_path):
    job = fixture(tmp_path)
    call = dict(job[0], event_id="valid")
    rows = [
        call,
        dict(call, event_id="bad", ref="N"),
        dict(call, event_id="sym1", alt="<INS>"),
        dict(call, event_id="sym2", alt="<INS>", length=80),
    ]
    events = review_rows(tmp_path, job, rows)
    assert len({e["event_id"] for e in events}) == len(events) == 4
    assert events[0]["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    for row in events[1:]:
        assert "INSERTION_REPRESENTATION_UNRESOLVED" in row["audit_flags"]
        assert row["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


@pytest.mark.parametrize(
    "names,expected",
    [
        ([["C0"], ["C1"]], "HELD"),
        ([["C0", "C1"], ["C2"]], "HELD"),
        ([["C0", "C1"], ["C2", "C3"]], "RESCUED"),
    ],
)
def test_same_case_sources_need_independent_links(tmp_path, names, expected):
    from minisv.trio_finalize import related
    from minisv.trio_pipeline import c3_events

    job, local = repeat_job(tmp_path, length=34)
    local["trid"] = "repeat"
    call = job[0]
    vcf = tmp_path / "grouped.vcf"
    vcf.write_text(
        "".join(
            f"chr1\t401\tcaller{i}\t{call['ref']}\t{call['alt']}\t.\tPASS\t"
            f"SVTYPE=INS;SVLEN=34;TRID=repeat;RNAMES={','.join(group)}\n"
            for i, group in enumerate(names)
        )
    )
    [grouped] = c3_events("child", vcf, [])
    assert related(grouped, local)
    grouped["compatible_local_event_ids"] = [local["event_id"]]
    [event] = review_rows(tmp_path, job, [grouped], [local])
    assert event["repeat_review"]["status"] == expected
    assert (event["tier"] == "HIGH_CONFIDENCE_CANDIDATE") == (expected == "RESCUED")
    assert event["c3_record_ids"] == ["caller0", "caller1"]


def test_disagreeing_length_cannot_use_valid_duplicate_to_pass(tmp_path):
    job = fixture(tmp_path)
    first = dict(job[0], event_id="ok")
    [event] = review_rows(
        tmp_path, job, [first, dict(first, event_id="bad", length=50)]
    )
    assert event["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    assert "INSERTION_REPRESENTATION_UNRESOLVED" in event["audit_flags"]
    assert event["c3_event_ids"] == ["bad", "ok"]


def test_siblings_are_not_deduplicated_together(tmp_path):
    from shutil import copyfile

    job = fixture(tmp_path)
    config = config_for(job)
    child = config["children"][0]
    sib = tmp_path / "sib.bam"
    copyfile(child["bam"], sib)
    copyfile(child["bam"] + ".bai", str(sib) + ".bai")
    children = {"child": child, "sib": dict(sample="sib", bam=str(sib))}
    rows = [dict(job[0], sample=s, event_id=s) for s in children]
    events = review_c3_only(rows, config, children, 0.08, 1, tmp_path)
    assert len(events) == 2
    assert {e["sample"] for e in events} == set(children)
    assert len({e["event_id"] for e in events}) == 2
