import copy
import json
import sys
import unittest

import pysam
import pytest

from minisv import trio_site_report as sr


class Reference:
    def fetch(self, chrom, a, b):
        return "A" * (b - a)


def make(name="a", delta=45, seq=None, role="F"):
    return dict(
        sample="C",
        family_id="F_M",
        chrom="chr1",
        start=500,
        end=600,
        type="INS",
        trid="t",
        child_sequence=seq or "C" * 60 + "A" * 100,
        child_model="C0.0",
        delta=delta,
        basis="PARENT_ALLELE",
        event_id=name,
        tier=sr.HC,
        audit_flags=[],
        parent_sequences={role + "0.0": "A" * (160 - delta)},
        flank_recheck={"C": dict(specific_names=["s/1/ccs", "s/2/ccs", "s/3/ccs"])},
    )


def ins(name, seq):
    return dict(
        make(name, len(seq)),
        end=500,
        child_sequence="A" * 200 + seq + "A" * 200,
        basis="REFERENCE",
        parent_sequences={},
    )


def index(items):
    return list(sr.report(items, Reference(), "test"))


class ReportTests(unittest.TestCase):
    def test_order_and_bands(self):
        a, b = make(), make("b", 60, role="M")
        before = copy.deepcopy([a, b])
        (z,) = index([a, b])
        self.assertEqual([z], index([b, a]))
        self.assertEqual(z["representative_by_band"], {"sv": "b", "short": "a"})
        self.assertTrue(z["origin_ambiguous"] and z["length_ambiguous"])
        self.assertEqual(before, z["source_records"])
        self.assertEqual(before, [a, b])

    def test_incompatible(self):
        a = make()
        for k, v in [
            ("sample", "Q"),
            ("family_id", "F"),
            ("chrom", "chr2"),
            ("start", 501),
            ("child_model", "C1.0"),
            ("trid", "t2"),
            ("audit_flags", ["VETO"]),
            ("child_sequence", "N" * 160),
        ]:
            self.assertEqual(len(index([a, dict(make("b"), **{k: v})])), 2)
        with self.assertRaises(ValueError):
            index([a, a])
        self.assertEqual(index([dict(a, tier="REVIEW_REQUIRED")]), [])
        bad = make("b")
        bad["flank_recheck"]["C"]["specific_names"] = [
            "s/1/ccs",
            "s/1/0_100",
            "s/3/ccs",
        ]
        self.assertEqual(len(index([a, bad])), 2)

    def test_reference(self):
        a = make(delta=60)
        b = ins("b", "C" * 60)
        self.assertEqual(index([a, b])[0]["status"], "SAME_CHILD_SEQUENCE")
        self.assertEqual(len(index([a, dict(b, child_sequence="A" * 459)])), 2)
        self.assertEqual(len(index([a, dict(b, child_sequence="C" * 460)])), 2)
        g = index(
            [
                ins("a", "C" * 60),
                ins("b", "T" * 4 + "C" * 56),
                ins("c", "C" * 56 + "T" * 4),
            ]
        )
        self.assertEqual(len(g), 3)
        self.assertTrue(all(t["status"] == "AMBIGUOUS_LINK" for t in g))


def test_exact_half_overlap_is_insufficient():
    a = make(delta=60)
    b = ins("b", "C" * 60)
    for row, prefix in [(a, "x"), (b, "y")]:
        row["flank_recheck"]["C"]["specific_names"] += [
            f"{prefix}/{i}/ccs" for i in range(3)
        ]
    assert len(index([a, b])) == 2
    b["flank_recheck"]["C"]["specific_names"].pop()
    assert len(index([a, b])) == 1


@pytest.mark.parametrize("names", ["reads", ["*", "b", "c"], [None, "b", "c"]])
def test_invalid_names_cannot_link_records(names):
    a, b = make(), make("b")
    for row in (a, b):
        row["flank_recheck"]["C"]["specific_names"] = names
    assert len(index([a, b])) == 2


@pytest.mark.parametrize(
    "size,band",
    [
        (29, "outside"),
        (30, "short"),
        (49, "short"),
        (50, "sv"),
        (50000, "sv"),
        (50001, "outside"),
    ],
)
def test_length_bands(size, band):
    a = dict(make(delta=-size), type="DEL")
    b = dict(a, event_id="b")
    groups = index([a, b])
    assert len(groups) == (2 if band == "outside" else 1)
    assert groups[0]["band"] == band
    assert index([a, make("c")])[0]["n"] == 1


def test_reference_branches_and_boundaries():
    a = ins("a", "C" * 50)
    assert len(index([a, ins("b", "T" * 4 + "C" * 46)])) == 1
    assert len(index([a, ins("b", "T" * 5 + "C" * 45)])) == 2
    assert len(index([a, make("short", 49)])) == 2
    for pos, n in [(199, 2), (200, 1)]:
        x = dict(a, start=pos, end=pos)
        assert len(index([x, dict(x, event_id="b")])) == n
    deletion = dict(a, type="DEL", delta=-50, end=550)
    assert len(index([deletion, dict(deletion, event_id="b")])) == 2


@pytest.mark.parametrize(
    "bad",
    [
        dict(delta=0),
        dict(delta=True),
        dict(delta=-30),
        dict(start=-1),
        dict(end=499),
        dict(sample=""),
        dict(basis="unknown"),
    ],
)
def test_bad_record_rejected(bad):
    with pytest.raises(ValueError):
        index([dict(make(), **bad)])


def test_report_command(tmp_path, monkeypatch):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "A" * 1200 + "\n")
    data = tmp_path / "all_reviewed.jsonl"
    records = [
        make(),
        make("b", 60),
        dict(make("c"), tier="REVIEW_REQUIRED"),
        dict(type="INV"),
    ]
    data.write_text("".join(json.dumps(x) + "\n" for x in records))
    original = data.read_bytes()
    out = tmp_path / "sites.jsonl"
    monkeypatch.setattr(
        sys, "argv", ["report", str(data), str(ref), str(out), "--dataset", "family"]
    )
    with pytest.raises(ValueError, match="index required"):
        sr.main()
    assert not out.exists() and not (tmp_path / "ref.fa.fai").exists()
    pysam.faidx(str(ref))
    sr.main()
    first = out.read_bytes()
    assert json.loads(first)["source_records"] == records[:2]
    with pytest.raises(FileExistsError):
        sr.main()
    assert out.read_bytes() == first
    assert data.read_bytes() == original
