import json
import os
import random
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

from minisv.trio_multipath import (
    Hold,
    exact_junction,
    reference_keys,
    reverse_complement,
    signatures,
)
from minisv.trio_pipeline import validate
from tests.test_trio_pipeline import fixture_files


@pytest.mark.parametrize(
    "groups,parent,expected",
    [
        (["abc"], "", True),
        (["ab", "bc"], "", False),
        (["ab", "abc"], "", True),
        (["ac"], "", False),
        (["abc"], "F", False),
        (["abc"], "M", False),
    ],
)
def test_junction_record_boundary(monkeypatch, groups, parent, expected):
    event = dict(
        chrom="chr1",
        start=500,
        reference_allele="C" * 400,
        assembly_projection={},
        parent_paths={"F0": "C" * 400},
        flank_recheck={"C": {"specific_names": list("abc")}},
    )
    call = dict(
        ref="C", alt="C" + "A" * 73, records=[{"names": list(g)} for g in groups]
    )

    def read_rows(role, *_):
        names = "abc" if role == "C" else ("d" if role == parent else "")
        return [
            dict(name=n, reverse=n == "b", sequence="C" * 200 + "A" * 73 + "C" * 200)
            for n in names
        ]

    monkeypatch.setattr("minisv.trio_c3_only.spanning_reads", read_rows)
    _, passed = exact_junction(call, event, {k: k for k in "CFM"})
    assert passed == expected


@pytest.mark.parametrize("bad_catalog", [True, "", "does-not-exist.json"])
def test_validate_multipath_catalog(tmp_path, bad_catalog):
    manifest, *_ = fixture_files(tmp_path)
    cfg = json.loads(manifest.read_text())
    cfg["multipath_catalog"] = bad_catalog
    with pytest.raises(ValueError, match="multipath_catalog"):
        validate(cfg, recompute_local=True)


def test_independent_markers():
    a = "".join(random.Random(35).choices("ACGT", k=1000))

    def change(pos):
        return "".join(
            ("T" if c != "T" else "A") if i in pos else c for i, c in enumerate(a)
        )

    assert len(signatures(a, change({200, 800}))) == 2
    with pytest.raises(Hold):
        signatures(a, change({200, 205}))
    with pytest.raises(Hold):
        signatures(a, a)


def test_build_and_bind_catalog(tmp_path):
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    exe = tmp_path / "counter"
    subprocess.run(
        [
            "c++",
            "-O2",
            "-std=c++17",
            str(scripts / "count_anchors.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    ref = tmp_path / "ref.fa"
    seq = "".join(random.Random(17).choices("ACGT", k=14000))
    first = seq[6735:6766]
    duplicate = first.lower() + "N" + reverse_complement(first)
    wrapped = "\n".join(duplicate[i : i + 11] for i in range(0, len(duplicate), 11))
    ref.write_text(f">chr1\n{seq}\n>dup\n{wrapped}\n")
    pysam.faidx(str(ref))
    vcf = tmp_path / "sites.vcf"
    vcf.write_text("chr1\t7000\tins\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=90\n")
    audit = tmp_path / "calls.json"
    audit.write_text(
        json.dumps(
            [
                dict(
                    chrom="chr1",
                    type="INS",
                    length=90,
                    ref="A",
                    basis="REFERENCE",
                    pos0=6999,
                )
            ]
        )
    )
    target = tmp_path / "anchors.json"
    cmd = [
        sys.executable,
        "-m",
        "scripts.build_anchors",
        "--counter",
        str(exe),
        str(ref),
    ]
    subprocess.run([*cmd, str(target), str(vcf)], cwd=scripts.parent, check=True)
    catalog = json.loads(target.read_text())
    assert catalog["counts"][first] == 3
    assert len(catalog["counts"]) == 30
    pair, size = reference_keys(str(ref), catalog, "chr1", 7000)
    assert size == 14000 and first not in pair[0]
    second = tmp_path / "other.json"
    subprocess.run([*cmd, str(second), str(audit)], cwd=scripts.parent, check=True)
    assert target.read_bytes() == second.read_bytes()
    with pytest.raises(subprocess.CalledProcessError):
        subprocess.run([*cmd, str(target), str(vcf)], cwd=scripts.parent, check=True)
    assert target.read_bytes() == second.read_bytes()
    with ref.open("a") as f:
        f.write("\n")
    with pytest.raises(Hold, match="STALE_CENSUS"):
        reference_keys(str(ref), catalog, "chr1", 7000)


def insertion_case(
    root, *, role="M", flank=0, control="shared", phase="valid", motif=None
):
    """Two long parental paths differing by two SNPs outside the common core."""
    rng = random.Random(513)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    x = 7000
    ins = "T" + dna(58) + "C"
    seq = dna(x - 1) + "A" + ins + "A" + dna(14000 - x - 61)
    if motif:
        ins = motif * 3
        seq = seq[:x] + motif * 4 + seq[x + 80 :]

    def change(c):
        return "A" if c != "A" else "C"

    other = (
        seq[:8200] + change(seq[8200]) + seq[8201:8600] + change(seq[8600]) + seq[8601:]
    )

    def fasta(k, text):
        path = root / f"{k}.fa"
        path.write_text(text)
        pysam.faidx(str(path))
        return str(path)

    ref = fasta("ref", f">chr1\n{seq}\n")
    paths = {}
    for key in ["F0", "F1", "M0", "M1"]:
        models = [("p", seq, ":14000")]
        if key.startswith("M"):
            cs = f":8200*{seq[8200]}{other[8200]}:399*{seq[8600]}{other[8600]}:5399"
            models.append(("q", other, cs))
        fp = fasta(key, "".join(f">{k}\n{s}\n" for k, s, _ in models))
        paf = root / f"{key}.paf"
        paf.write_text(
            "".join(
                f"{k}\t14000\t0\t14000\t+\tchr1\t14000\t0\t14000\t14000\t14000\t60\tcs:Z:{cs}\n"
                for k, _, cs in models
            )
        )
        paths[key] = dict(fasta=fp, paf=str(paf))
    bams = {}
    for sample in "CFM":
        fp = root / f"{sample}.bam"
        with pysam.AlignmentFile(
            fp, "wb", header={"SQ": [{"SN": "chr1", "LN": 14000}]}
        ) as bam:
            for i in range(12):
                read = pysam.AlignedSegment(bam.header)
                read.query_name = f"{sample}{i}"
                read.reference_id = read.reference_start = 0
                read.mapping_quality = 60
                read.flag = 16 * (i % 2)
                hp = 1 + i // 6
                if phase == "inverted":
                    hp = 3 - hp
                if phase == "conflict" and i == 0:
                    hp = 2
                read.set_tag("HP", hp)
                read.set_tag("PS", 200 if phase == "split" and hp == 2 else 100)
                if phase == "weak" and i >= 8:
                    read.set_tag("HP", None)
                if phase == "one_strand" and i >= 6:
                    read.flag = 0
                expanded = sample == "C" and i < 6
                s = other if sample == "M" and i >= 6 else seq
                if phase == "displaced" and sample == "M":
                    s = (
                        s[:300]
                        + s[8185:8216]
                        + s[8585:8616]
                        + s[362:8185]
                        + "A" * 31
                        + s[8216:8585]
                        + "T" * 31
                        + s[8616:]
                    )
                read.cigarstring = "7000M60I7000M" if expanded else "14000M"
                if motif and expanded:
                    read.cigarstring = "7040M60I6960M"
                if motif and (sample == "M" or (sample == "C" and not expanded)):
                    s = s[:7065] + "G" * 10 + s[7075:]
                read.query_sequence = seq[:x] + ins + seq[x:] if expanded else s
                bam.write(read)
            if sample == role and flank:
                # At x the read lacks the left 50 bp. At x+60 it spans both sides.
                y = x + len(ins)
                r = pysam.AlignedSegment(bam.header)
                r.query_name = "carrier"
                r.reference_id, r.reference_start = 0, y - flank
                r.mapping_quality = 60
                carried = (
                    ins
                    if control == "shared"
                    else "T" * (12 if control == "short" else 60)
                )
                r.cigarstring = f"{flank}M{len(carried)}I250M"
                r.query_sequence = seq[y - flank : y] + carried + seq[y : y + 250]
                bam.write(r)
        pysam.index(str(fp))
        bams[sample] = str(fp)
    counts = {seq[x + i - 15 : x + i + 16]: 1 for i in (-950, -250, 250, 950)}
    catalog = root / "counts.json"
    from minisv.trio_anchors import payload, reference_signature

    catalog.write_text(json.dumps(payload(reference_signature(ref), counts)))
    names = [f"C{i}" for i in range(6)]
    call = dict(
        sample="child",
        chrom="chr1",
        type="INS",
        basis="REFERENCE",
        pos0=x - 1,
        ref="A",
        alt="A" + ins,
        length=60,
        record_ids=["caller"],
        records=[dict(id="caller", names=names)],
    )
    return (call, ref, bams, paths, 0.08, "family"), catalog


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize(
    "flank,control",
    [
        (0, "shared"),
        (49, "shared"),
        (50, "shared"),
        (50, "other"),
        (50, "short"),
        (199, "shared"),
        (200, "shared"),
    ],
)
def test_equivalent_parent_junction_veto(tmp_path, role, flank, control):
    from minisv.trio_multipath import review_mp
    from minisv.trio_repeat_review import review_f05

    job, cat = insertion_case(tmp_path, role=role, flank=flank, control=control)
    before = review_f05(job)
    assert before["audit_flags"] == ["PARENT_ASSEMBLY_PATH_UNRESOLVED"]
    result = review_mp(job, [], cat, tmp_path / "resolved")
    if control == "other":
        audit = result["path_resolution"]
        assert result["tier"] == before["tier"]
        assert audit["reason"] == "parent_junction_unresolved"
        assert not audit["parent_junction_matches"]
    elif flank >= 50 and control == "shared":
        assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
        if flank == 50:
            for key in ("tier", "audit_flags", "parent_placement_check"):
                assert result[key] == before[key]
            audit = result["path_resolution"]
            assert audit["reason"] == "parent_junction_match"
            assert any(
                v["role"] == role and v["name"] == "carrier" and v["start"] == 7060
                for v in audit["parent_junction_matches"]
            )
    else:
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
        assert result["path_resolution"]["exact_junction"]["C"] == [3, 3]


@pytest.mark.parametrize(
    "phase", ["weak", "one_strand", "split", "conflict", "displaced", "inverted"]
)
def test_multipath_requires_a_single_locally_supported_phase(tmp_path, phase):
    from minisv.trio_multipath import review_mp

    job, cat = insertion_case(tmp_path, phase=phase)
    event = review_mp(job, [], cat, tmp_path / "resolved")
    assert (event["tier"] == "HIGH_CONFIDENCE_CANDIDATE") == (phase == "inverted")


@pytest.mark.parametrize(
    "problem",
    ["local", "repeat", "sibling", "veto", "basis", "rate", "negative", "mixed"],
)
def test_unresolved_scope_is_not_a_retry(tmp_path, problem):
    from minisv.trio_multipath import review_mp

    job, cat = insertion_case(tmp_path)
    call = job[0]
    if problem == "local":
        call["compatible_local_event_ids"] = ["evt"]
    if problem == "repeat":
        call["overlapping_local_loci"] = ["tr"]
    if problem == "sibling":
        call["same_sequence_siblings"] = ["sib"]
    if problem == "veto":
        call["audit_flags"] = ["OTHER"]
    if problem == "basis":
        call["basis"] = "PARENT_ALLELE"
    if problem == "negative":
        call["records"][0]["info"] = {"SVLEN": "-60"}
    if problem == "mixed":
        call["records"][0]["info"] = {"SVLEN_SOURCE": "PARENT_ALLELE"}
    if problem == "rate":
        job = (*job[:4], 0.09, job[5])
    event = review_mp(job, [], cat, tmp_path / "unused")
    assert event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert not (tmp_path / "unused").exists()


@pytest.mark.parametrize(
    "fault",
    ["changed_ref", "changed_index", "duplicate", "bool", "fraction", "wrong_count"],
)
def test_catalog_integrity(tmp_path, fault):
    from minisv.trio_multipath import review_mp

    job, path = insertion_case(tmp_path)
    catalog = json.loads(path.read_text())
    if fault in ("changed_ref", "changed_index"):
        f = Path(job[1] + (".fai" if fault == "changed_index" else ""))
        stat = f.stat()
        raw = f.read_bytes()
        # Same size and mtime. Even a remote change can alter global uniqueness.
        if fault == "changed_ref":
            raw = raw[:7] + (b"A" if raw[7] != 65 else b"C") + raw[8:]
        else:
            raw = raw.replace(b"14001", b"14002")
        f.write_bytes(raw)
        os.utime(f, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    elif fault == "duplicate":
        path.write_text('{"counts":{},' + path.read_text()[1:])
    else:
        k = next(iter(catalog["counts"]))
        catalog["counts"][k] = {"bool": True, "fraction": 1.0, "wrong_count": 2}[fault]
        path.write_text(json.dumps(catalog))
    event = review_mp(job, [], path, tmp_path / "unused")
    assert event["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    assert event["path_resolution"]["reason"] in ("STALE_CENSUS", "INVALID_CENSUS")
    assert not (tmp_path / "unused").exists()


def test_catalog_checked_before_starting_run(tmp_path):
    from minisv.trio_pipeline import run

    manifest, *_ = fixture_files(tmp_path)
    cfg = json.loads(manifest.read_text())
    path = tmp_path / "broken.json"
    path.write_text("{}")
    cfg["multipath_catalog"] = str(path)
    manifest.write_text(json.dumps(cfg))
    with pytest.raises(ValueError, match="multipath_catalog"):
        run(manifest, tmp_path / "unused", workers=1)
    assert not (tmp_path / "unused").exists()


def test_projection_cannot_write_through_dangling_symlink(tmp_path):
    from minisv.trio_multipath import digest, review_mp
    from minisv.trio_repeat_review import review_f05

    job, cat = insertion_case(tmp_path)
    event = review_f05(job)
    root = tmp_path / "resolved"
    folder = root / digest(event["event_id"])
    folder.mkdir(parents=True)
    victim = tmp_path / "untouched"
    (folder / "M0.paf").symlink_to(victim)
    result = review_mp(job, [], cat, root)
    assert not victim.exists()
    assert result["path_resolution"]["reason"] == "STALE_PROJECTION"
    assert result["tier"] == event["tier"]


def test_concurrent_identical_projections(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    from minisv.trio_multipath import review_mp

    job, cat = insertion_case(tmp_path)
    with ThreadPoolExecutor(2) as pool:
        rows = list(
            pool.map(lambda _: review_mp(job, [], cat, tmp_path / "resolved"), range(2))
        )
    assert rows[0] == rows[1] and rows[0]["tier"] == "HIGH_CONFIDENCE_CANDIDATE"


def test_no_cross_background_pooling(monkeypatch):
    from minisv.trio_multipath import exact_junction

    ref = "C" * 400
    other = ref[:195] + "T" + ref[196:]
    call = dict(ref="C", alt="C" + "A" * 60, records=[dict(names=list("abc"))])
    event = dict(
        chrom="chr1",
        start=500,
        reference_allele=ref,
        assembly_projection={"F0": {}},
        parent_paths={"F0": other},
        flank_recheck={"C": {"specific_names": list("abc")}},
    )
    monkeypatch.setattr(
        "minisv.trio_insertion._project_path", lambda *args: (other, 200, {})
    )

    def rows(role, *args):
        if role != "C":
            return []
        return [
            dict(name=n, reverse=n == "c", sequence=seq[:200] + "A" * 60 + seq[200:])
            for n, seq in zip("abc", [ref, ref, other], strict=True)
        ]

    monkeypatch.setattr("minisv.trio_c3_only.spanning_reads", rows)
    _, ok = exact_junction(call, event, {r: r for r in "CFM"})
    assert not ok


@pytest.mark.parametrize("offset,shared", [(0, True), (60, True), (60, False)])
def test_family_checks_sibling_allele_before_promotion(tmp_path, offset, shared):
    from shutil import copyfile

    from minisv.trio_pipeline import run

    job, cat = insertion_case(tmp_path)
    call, ref, bams, paths = job[:4]
    config = dict(
        reference=ref,
        father=dict(sample="dad", bam=bams["F"]),
        mother=dict(sample="mom", bam=bams["M"]),
        parent_haplotype_alignments=paths,
        multipath_catalog=str(cat),
        children=[],
    )
    with pysam.FastaFile(ref) as fa:
        seq = fa.fetch("chr1")
    for sample, position in [("child", 7000), ("sib", 7000 + offset)]:
        path = tmp_path / (sample + ".bam")
        copyfile(bams["C"], path)
        pysam.index(str(path))
        vcf = tmp_path / (sample + ".vcf")
        ins = call["alt"][1:] if shared or sample == "child" else "T" * 60
        anchor = seq[position - 1]
        vcf.write_text(
            f"chr1\t{position}\t{sample}.ins\t{anchor}\t{anchor+ins}\t.\tPASS\tSVTYPE=INS;SVLEN=60;RNAMES=C0,C1,C2,C3,C4,C5\n"
        )
        config["children"].append(dict(sample=sample, bam=str(path), c3_vcf=str(vcf)))
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(config))
    out = tmp_path / "out"
    run(manifest, out, workers=2)
    rows = [
        json.loads(line)
        for line in (out / "all_reviewed.jsonl").read_text().splitlines()
    ]
    assert len(rows) == 2
    (child,) = [e for e in rows if e["sample"] == "child"]
    assert (child["tier"] == "HIGH_CONFIDENCE_CANDIDATE") == (not shared)
    assert bool((out / "high_confidence_candidates.jsonl").read_text()) == (not shared)
    if shared:
        assert child["path_resolution"]["reason"] == "SHARED_SIBLING_ALLELE"
