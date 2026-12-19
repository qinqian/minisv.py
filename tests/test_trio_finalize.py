import json
import tempfile
import unittest
from pathlib import Path

import pytest

from minisv.trio_finalize import classify, process_locus, run


def read(name, distance, parent_distance=100):
    return dict(
        name=name,
        length=1000,
        distances={
            "C0.0": distance,
            **{f"{r}{i}.0": parent_distance for r in "FM" for i in range(2)},
        },
    )


def fixture():
    parents = [read(f"p{i}", 100, 0) for i in range(10)]
    return dict(
        child="child",
        trid="chr1_100_200_TR",
        models={
            "C0.0": "A" * 100,
            **{f"{r}{i}.0": "A" * 160 for r in "FM" for i in range(2)},
        },
        family={
            r: dict(
                gt=[1, 1],
                alleles=[
                    dict(index=i, length=160, sequences=["A" * 160]) for i in range(2)
                ],
            )
            for r in "FM"
        },
        full_reads={
            "C": [read("c1", 30), read("c2", 40), read("c3", 60)],
            "F": parents,
            "M": parents,
        },
        transmissions=[
            dict(
                total_edit_distance=60,
                paternal_child="C0.0",
                father="F0.0",
                maternal_child="C0.0",
                mother="M0.0",
            )
        ],
    )


class FinalizeTests(unittest.TestCase):
    def test_threshold_boundary(self):
        data = fixture()
        self.assertEqual(classify(data, "C0.0", -60, 0.05)["status"], "REVIEW")
        self.assertEqual(classify(data, "C0.0", -60, 0.06)["status"], "RULE_PASS")

    def test_parent_rechecked_at_each_rate(self):
        data = fixture()
        data["full_reads"]["F"][0] = read("parent_alt", 70)
        self.assertEqual(classify(data, "C0.0", -60, 0.06)["status"], "RULE_PASS")
        self.assertIn(
            "PARENT_TARGET_SUPPORT", classify(data, "C0.0", -60, 0.08)["reasons"]
        )

    def test_low_parent_depth(self):
        data = fixture()
        data["full_reads"]["M"] = data["full_reads"]["M"][:9]
        self.assertIn(
            "PARENT_SPANNING_DEPTH_LT_MIN", classify(data, "C0.0", -60, 0.08)["reasons"]
        )

    def test_duplicate_molecule_rejected(self):
        data = fixture()
        data["full_reads"]["C"].append(data["full_reads"]["C"][0])
        with self.assertRaises(ValueError):
            classify(data, "C0.0", -60, 0.08)

    def test_local_only_event_and_parent_ties(self):
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp) / "local.json"
            p.write_text(json.dumps(fixture()))
            result = process_locus(("child", str(p), [0.05, 0.06, 0.08]))
            self.assertEqual(len(result["events"]), 1)
            event = result["events"][0]
            self.assertTrue(event["origin_ambiguous"])
            self.assertEqual(event["delta"], -60)
            self.assertEqual(event["evidence"]["0.06"]["status"], "RULE_PASS")

    def test_end_to_end_without_c3_or_truth(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            local = root / "local"
            local.mkdir()
            (local / "x.json").write_text(json.dumps(fixture()))
            (root / "c3.json").write_text("[]")
            manifest = root / "manifest.json"
            manifest.write_text(
                json.dumps(
                    dict(
                        samples=[dict(sample="child", local_directory=str(local))],
                        c3_audit=str(root / "c3.json"),
                    )
                )
            )
            summary = run(manifest, root / "out", workers=1)
            self.assertEqual(summary["0.05"]["rule_pass_events"], 0)
            self.assertEqual(summary["0.06"]["rule_pass_events"], 1)
            self.assertEqual(
                json.loads((root / "out/status.json").read_text())["stage"], "COMPLETE"
            )


def test_ambiguous_output_and_invalid_identifiers(tmp_path):
    from minisv.trio_finalize import catalog_interval
    from minisv.trio_local import file_component

    with pytest.raises(ValueError, match="overwrite"):
        run(tmp_path / "unused", tmp_path / "output", rates=[0.08, 0.081])
    for value in ["..", "a/b", "a\\b", "  "]:
        with pytest.raises(ValueError):
            file_component(value)
    assert catalog_interval({"trid": "chr_A_20_80_1_2"}) == ("chr_A", 20, 80)
    assert catalog_interval(
        {"trid": "locus", "chrom": "chr_A", "start": 20, "end": 80}
    ) == ("chr_A", 20, 80)


def test_cached_transmission_order_does_not_change_event(tmp_path):
    data = fixture()
    data["transmissions"].insert(0, dict(total_edit_distance=200))
    path = tmp_path / "local.json"
    path.write_text(json.dumps(data))
    assert process_locus(("child", str(path), [0.08]))["events"][0]["delta"] == -60


@pytest.mark.parametrize(
    "names,expected", [(["c1", "c2"], True), (["c1", "c1"], False)]
)
def test_c3_compatibility_cannot_promote_failed_local_evidence(
    tmp_path, names, expected
):
    local = tmp_path / "local"
    local.mkdir()
    (local / "event.json").write_text(json.dumps(fixture()))
    evidence = dict(
        sample="child",
        chrom="chr1",
        type="DEL",
        length=60,
        overlapping_local_loci=["chr1_100_200_TR"],
        event_id="c3",
        record_ids=["call"],
        records=[dict(names=names)],
    )
    c3 = tmp_path / "c3.json"
    c3.write_text(json.dumps([evidence]))
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(
            dict(
                samples=[dict(sample="child", local_directory=str(local))],
                c3_audit=str(c3),
            )
        )
    )
    out = tmp_path / "results"
    summary = run(manifest, out, rates=[0.05], workers=1)
    event = json.loads((out / "all_local_events.jsonl").read_text())
    assert bool(event["c3_event_ids"]) == expected
    assert summary["0.05"]["rule_pass_events"] == 0
    assert (out / "rule_pass_05.jsonl").read_bytes() == b""


def test_sweep_refuses_alias_and_cleans_up_partial_failure(tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    data = fixture()
    data["full_reads"]["F"][0]["distances"]["F0.0"] = -1
    (cache / "bad.json").write_text(json.dumps(data))
    manifest = tmp_path / "manifest.json"
    manifest.write_text(
        json.dumps(dict(samples=[dict(sample="child", local_directory=str(cache))]))
    )
    before = manifest.read_bytes()
    alias = tmp_path / "output"
    alias.symlink_to(manifest)
    with pytest.raises(FileExistsError):
        run(manifest, alias, workers=1)
    with pytest.raises(ValueError, match="Invalid cached"):
        run(manifest, tmp_path / "failed", workers=1)
    assert not (tmp_path / "failed").exists()
    assert manifest.read_bytes() == before


if __name__ == "__main__":
    unittest.main()
