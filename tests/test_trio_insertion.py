import random

import pysam
import pytest

from minisv.trio_insertion import project_target, review_insertion


def fixture(
    tmp_path,
    parent_target=False,
    father_snp=False,
    neighbor=False,
    length=34,
    repeat=False,
):
    seq = "".join(random.Random(4).choices("ACGT", k=1000))
    ins = ("ACGTTGCA" * 7)[:length]
    if repeat:
        seq = seq[:401] + ins * 2 + seq[401 + 2 * length :]
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + seq + "\n")
    pysam.faidx(str(ref))
    haps = {}
    for key in ("F0", "F1", "M0", "M1"):
        model = seq
        cs = ":1000"
        if key == "F1" and father_snp:
            model = seq[:300] + ("A" if seq[300] != "A" else "C") + seq[301:]
            cs = ":300*" + seq[300].lower() + model[300].lower() + ":699"
        fa = tmp_path / f"{key}.fa"
        fa.write_text(">ctg\n" + model + "\n")
        pysam.faidx(str(fa))
        paf = tmp_path / f"{key}.paf"
        paf.write_text(
            f"ctg\t1000\t0\t1000\t+\tchr1\t1000\t0\t1000\t1000\t1000\t60\tcs:Z:{cs}\n"
        )
        haps[key] = dict(fasta=str(fa), paf=str(paf))
    bams = {}
    for role in ("C", "F", "M"):
        path = tmp_path / f"{role}.bam"
        with pysam.AlignmentFile(
            path, "wb", header={"SQ": [{"SN": "chr1", "LN": 1000}]}
        ) as bam:
            for i in range(12):
                read = pysam.AlignedSegment()
                read.query_name = f"{role}{i}"
                read.reference_id = 0
                read.reference_start = 0
                read.mapping_quality = 60
                read.flag = 16 if i % 2 else 0
                target = (
                    role == "C" and i < 6 or parent_target and role == "F" and i == 0
                )
                if target:
                    read.query_sequence = seq[:401] + ins + seq[401:]
                    read.cigartuples = [(0, 401), (1, len(ins)), (0, 599)]
                elif neighbor and role == "F":
                    read.query_sequence = seq[:92] + "A" * 26 + seq[92:]
                    read.cigartuples = [(0, 92), (1, 26), (0, 908)]
                else:
                    read.query_sequence = seq
                    read.cigartuples = [(0, 1000)]
                bam.write(read)
        pysam.index(str(path))
        bams[role] = str(path)
    call = dict(
        sample="child",
        type="INS",
        basis="REFERENCE",
        chrom="chr1",
        pos0=400,
        ref=seq[400],
        alt=seq[400] + ins,
        length=len(ins),
        record_ids=["caller"],
    )
    return call, str(ref), bams, haps, 0.08, "family"


def test_34_bp_ins_requires_molecules_and_four_parent_paths(tmp_path):
    result = review_insertion(fixture(tmp_path))
    assert result["delta"] == 34
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["variant_class"] == "de_novo_indel"
    assert result["flank_recheck"]["C"]["specific"] == 6
    assert len(result["flank_recheck"]["C"]["strands"]) == 2
    assert result["parent_allele_coverage"]["F"][0]["models"] == ["F0", "F1"]


def test_parent_target_prevents_strict_high_confidence(tmp_path):
    result = review_insertion(fixture(tmp_path, parent_target=True))
    assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in result["audit_flags"]
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


def test_distinct_but_unreadable_parent_paths_remain_unresolved(tmp_path):
    result = review_insertion(fixture(tmp_path, father_snp=True))
    assert "PARENT_ALLELE_COVERAGE_UNRESOLVED" in result["audit_flags"]


def test_parent_neighbor_is_not_the_target(tmp_path):
    result = review_insertion(fixture(tmp_path, neighbor=True))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["flank_recheck"]["F"]["target"] == 0


def test_symbolic_insertion_and_29_bp_rejected(tmp_path):
    job = list(fixture(tmp_path))
    job[0]["alt"] = "<INS>"
    assert review_insertion(job)["parent_placement_check"] == {
        role: {"status": "SKIPPED"} for role in "FM"
    }
    assert review_insertion(job)["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    job[0]["alt"] = job[0]["ref"] + "A" * 29
    job[0]["length"] = 29
    assert review_insertion(job)["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


@pytest.mark.parametrize("length", [30, 33, 49, 50])
def test_indel_sv_boundary_with_actual_bam_molecules(tmp_path, length):
    result = review_insertion(fixture(tmp_path, length=length))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["delta"] == length
    assert result["variant_class"] == ("de_novo_indel" if length < 50 else "de_novo_SV")


def test_assembly_projection_rejects_gap_boundary_and_invalid_span():
    f = "ctg 1034 0 1034 + chr1 1000 0 1000 1000 1034 60".split()
    f.append("cs:Z::401+" + "a" * 34 + ":599")
    assert project_target(f, 401) is None
    assert project_target(f, 500) == 534
    f[8] = "999"
    assert project_target(f, 500) is None


def test_distinct_insertions_preserve_source_ids(tmp_path):
    job = fixture(tmp_path)
    job[0]["event_id"] = "original"
    first = review_insertion(job)
    job[0]["alt"] = job[0]["ref"] + "C" * 34
    assert review_insertion(job)["event_id"] != first["event_id"]
    assert first["c3_event_ids"] == ["original"]


@pytest.mark.parametrize(
    "change",
    ["missing", "reuse", "ambiguous", "bad_cs", "wrong_span", "mapq", "strand"],
)
def test_parent_path_must_be_independent_and_projectable(tmp_path, change):
    job = fixture(tmp_path)
    haps = job[3]
    paf = tmp_path / "M0.paf"
    text = paf.read_text()
    if change == "missing":
        del haps["M1"]
    elif change == "reuse":
        haps["F1"] = haps["F0"]
    elif change == "ambiguous":
        paf.write_text(text + text)
    elif change == "bad_cs":
        paf.write_text(text.replace(":1000", ":999"))
    elif change == "wrong_span":
        paf.write_text(text.replace("chr1\t1000", "chr1\t1200"))
    elif change == "mapq":
        paf.write_text(text.replace("\t60\t", "\t255\t"))
    else:
        paf.write_text(text.replace("\t+\t", "\t?\t"))
    result = review_insertion(job)
    assert "PARENT_ASSEMBLY_PATH_UNRESOLVED" in result["audit_flags"]
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"


def test_reverse_assembly_and_input_integrity(tmp_path):
    from minisv.trio_insertion import reverse_complement

    job = fixture(tmp_path)
    fa = tmp_path / "F1.fa"
    original = fa.read_text().splitlines()[1]
    fa.write_text(">ctg\n" + reverse_complement(original) + "\n")
    pysam.faidx(str(fa))
    paf = tmp_path / "F1.paf"
    paf.write_text(paf.read_text().replace("\t+\t", "\t-\t"))

    def snapshot():
        return {p.name: p.read_bytes() for p in tmp_path.iterdir()}

    before = snapshot()
    result = review_insertion(job)
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["parent_paths"]["F1"] == original[201:601]
    assert result["assembly_projection"]["F1"]["strand"] == "-"
    assert snapshot() == before


@pytest.mark.parametrize(
    "field,value",
    [("type", "DEL"), ("basis", "PARENT_ALLELE"), ("length", 33), ("ref", "")],
)
def test_invalid_insertion_representation(tmp_path, field, value):
    job = fixture(tmp_path)
    job[0][field] = value
    assert "INSERTION_REPRESENTATION_UNRESOLVED" in review_insertion(job)["audit_flags"]


def test_linked_insertion_does_not_bypass_local_review(tmp_path):
    job = fixture(tmp_path)
    job[0]["compatible_local_event_ids"] = ["local.1"]
    job[0]["audit_flags"] = ["INCOMPLETE_PARENT_GENOTYPE"]
    result = review_insertion(job)
    assert result["tier"] == "REVIEW_REQUIRED"
    assert set(result["audit_flags"]) == {
        "POSSIBLE_LOCAL_DUPLICATE",
        "INCOMPLETE_PARENT_GENOTYPE",
    }


@pytest.mark.parametrize("index", ["ref.fa.fai", "F1.fa.fai", "M0.fa.fai"])
def test_review_never_creates_missing_indexes(tmp_path, index):
    job = fixture(tmp_path)
    path = tmp_path / index
    path.rename(tmp_path / "unused.index")
    with pytest.raises(ValueError, match="FASTA index required"):
        review_insertion(job)
    assert not path.exists()


def test_longer_flanks_resolve_parent_paths_without_changing_child_test(tmp_path):
    job = list(fixture(tmp_path))
    # Center a full 500 bp window on the insertion. The two paternal
    # haplotypes differ by one base locally and six across the wider window.
    with pysam.FastaFile(job[1]) as fasta:
        ref = fasta.fetch("chr1")
    insert = job[0]["alt"][1:]
    job[0].update(pos0=499, ref=ref[499], alt=ref[499] + insert)
    sites = [100, 120, 140, 160, 180, 350]
    seq, cs, start = list(ref), [], 0
    for site in sites:
        seq[site] = "C" if ref[site] == "A" else "A"
        cs.append(f":{site-start}*{ref[site].lower()}{seq[site].lower()}")
        start = site + 1
    cs.append(f":{len(ref)-start}")
    paternal = "".join(seq)
    fa = tmp_path / "F1.fa"
    fa.write_text(">ctg\n" + paternal + "\n")
    pysam.faidx(str(fa))
    paf = tmp_path / "F1.paf"
    paf.write_text(
        paf.read_text()
        .replace(":1000", "".join(cs))
        .replace("\t1000\t1000\t60", "\t994\t1000\t60")
    )
    for role in ("C", "F"):
        path = tmp_path / f"{role}.wide.bam"
        with pysam.AlignmentFile(job[2][role]) as src, pysam.AlignmentFile(
            path, "wb", template=src
        ) as dst:
            for i, read in enumerate(src):
                if i < 6 and role == "C":
                    read.query_sequence = ref[:500] + insert + ref[500:]
                    read.cigarstring = f"500M{len(insert)}I500M"
                if i < 6 and role == "F":
                    read.query_sequence = paternal
                dst.write(read)
        pysam.index(str(path))
        job[2][role] = str(path)
    result = review_insertion(job)
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["parent_readability_flank"] == 500
    assert len(result["child_sequence"]) == 434
    assert [
        row["discriminating_reads"] for row in result["parent_allele_coverage"]["F"]
    ] == [6, 6]


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("flank", [49, 50, 199, 200])
@pytest.mark.parametrize("phased", [False, True])
def test_independent_insertion_junction(tmp_path, role, side, flank, phased):
    from tests.test_trio_c3_only import add_junction_read, assert_junction

    job = fixture(tmp_path)
    add_junction_read(
        job, tmp_path, role, side, flank, phased, insertion=job[0]["alt"][1:]
    )
    result = review_insertion(job)
    assert_junction(result, role, flank)
    assert result["flank_recheck"][role]["target"] == int(flank == 200)


def insertion_job(tmp_path, role, direction, mode):
    from tests.test_trio_c3_only import indexed_trio

    rng = random.Random(94)
    # A tandem copy allows the aligner to rotate the inserted sequence.
    repeat = "".join(rng.choices("ACGT", k=3616))
    seq = (
        "".join(rng.choices("ACGT", k=350))
        + repeat
        + "".join(rng.choices("ACGT", k=350))
    )
    anchor = 2100
    other = anchor + 985 * direction
    carrier = seq[:350] + repeat + seq[350:]
    inserted = carrier[anchor : anchor + 3616]
    for pos in (anchor, other):
        assert carrier[:pos] + carrier[pos + 3616 :] == seq
    reads = {}
    for sample in "CFM":
        reads[sample] = []
        for i in range(12):
            item = (f"{sample}{i}", 0, f"{len(seq)}M", seq)
            if i < 6 and (sample == "C" or (sample == role and mode != "reference")):
                pos = anchor if sample == "C" else other
                bases = carrier
                if sample == role and mode in ("unrelated", "unrelated_short_child"):
                    bases = seq[:pos] + "G" * 3616 + seq[pos:]
                lo, hi = 0, len(seq)
                if mode == "asymmetric":
                    lo, hi = min(anchor, other) - 215, max(anchor, other) + 20
                    if direction < 0:
                        lo, hi = min(anchor, other) - 20, max(anchor, other) + 215
                if mode in ("no_overlap", "unrelated_short_child") and sample == "C":
                    lo, hi = anchor - 250, anchor + 250
                item = (item[0], lo, f"{pos-lo}M3616I{hi-pos}M", bases[lo : hi + 3616])
            reads[sample].append(item)
    ref, bams = indexed_trio(tmp_path, seq, reads)
    haps = {}
    n = len(seq)
    for key in ("F0", "F1", "M0", "M1"):
        fa = tmp_path / f"{key}.fa"
        fa.write_text(f">ctg\n{seq}\n")
        pysam.faidx(str(fa))
        paf = tmp_path / f"{key}.paf"
        paf.write_text(
            f"ctg\t{n}\t0\t{n}\t+\tchr1\t{n}\t0\t{n}\t{n}\t{n}\t60\tcs:Z::{n}\n"
        )
        haps[key] = dict(fasta=str(fa), paf=str(paf))
    base = seq[anchor - 1]
    call = dict(
        sample="child",
        chrom="chr1",
        type="INS",
        basis="REFERENCE",
        pos0=anchor - 1,
        length=3616,
        ref=base,
        alt=base + inserted,
    )
    return call, ref, bams, haps, 0.08, "family"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("direction", [-1, 1])
@pytest.mark.parametrize(
    "mode",
    [
        "shifted",
        "asymmetric",
        "unrelated",
        "reference",
        "no_overlap",
        "unrelated_short_child",
    ],
)
def test_shifted_insertion(tmp_path, role, direction, mode):
    result = review_insertion(insertion_job(tmp_path, role, direction, mode))
    if mode in ("shifted", "asymmetric", "no_overlap"):
        assert result["tier"] == "REVIEW_REQUIRED"
    else:
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    audit = result["parent_placement_check"][role]
    if mode in ("shifted", "asymmetric"):
        assert "SHIFTED_PARENT_SUPPORT" in result["audit_flags"]
        assert audit["status"] == "MATCH"
        assert audit["shifted_names"] == [f"{role}{i}" for i in range(6)]
    elif mode == "no_overlap":
        assert "PLACEMENT_CHECK_INCONCLUSIVE" in result["audit_flags"]
        assert audit["status"] == "INCONCLUSIVE"
        assert not audit["shifted_names"]
        assert audit["unresolved_names"] == [f"{role}{i}" for i in range(6)]
    else:
        assert audit["status"] == "NEGATIVE"


def wide_readability_job(tmp_path, role, flank, mode):
    """The paths first become distinguishable beyond the preceding window."""
    from tests.test_trio_c3_only import indexed_trio

    anchor = 5100
    n = 2 * anchor
    ref = "".join(random.Random(122).choices("ACGT", k=n))
    insert = "GATCA" * 12
    # One local SNP prevents collapsing distinct paths at the first window.
    offsets = [100] + [flank - 500 + 30 * i for i in range(4)]
    if mode == "four_edits":
        offsets.pop()
    sites = sorted(anchor + (x if role == "F" else -x) for x in offsets)
    hap, cs, start = list(ref), [], 0
    for site in sites:
        hap[site] = "C" if ref[site] == "A" else "A"
        cs.append(f":{site-start}*{ref[site].lower()}{hap[site].lower()}")
        start = site + 1
    cs.append(f":{n-start}")
    hap = "".join(hap)
    haps = {}
    for key in ("F0", "F1", "M0", "M1"):
        changed = key == role + "1"
        seq = hap if changed else ref
        matches = n - len(sites) if changed else n
        tag = "".join(cs) if changed else f":{n}"
        fa = tmp_path / f"{key}.fa"
        fa.write_text(f">ctg\n{seq}\n")
        pysam.faidx(str(fa))
        paf = tmp_path / f"{key}.paf"
        paf.write_text(
            f"ctg\t{n}\t0\t{n}\t+\tchr1\t{n}\t0\t{n}\t{matches}\t{n}\t60\tcs:Z:{tag}\n"
        )
        haps[key] = dict(fasta=str(fa), paf=str(paf))

    reads = {s: [] for s in "CFM"}
    for sample in reads:
        for i in range(12):
            width = 250 if sample == "C" else flank
            if sample == role and i >= (9 if mode == "low_depth" else 10):
                width = 2000
            copies = 2 if mode == "two_reads" else 3
            seq = hap if sample == role and i < copies else ref
            carrier = (sample == "C" and i < 6) or (
                mode == "inherited" and sample == role and i == 8
            )
            middle = insert if carrier else ""
            cigar = f"{width}M60I{width}M" if carrier else f"{2*width}M"
            left = anchor - width
            bases = seq[left:anchor] + middle + seq[anchor : anchor + width]
            reads[sample].append((f"{sample}{i}", left, cigar, bases))
    base = ref[anchor - 1]
    call = dict(
        sample="child",
        chrom="chr1",
        type="INS",
        basis="REFERENCE",
        pos0=anchor - 1,
        length=len(insert),
        ref=base,
        alt=base + insert,
    )
    return call, *indexed_trio(tmp_path, ref, reads), haps, 0.08, "family"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("flank", [3000, 4000, 5000])
def test_first_readable_parent_window(tmp_path, role, flank):
    result = review_insertion(wide_readability_job(tmp_path, role, flank, "pass"))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["parent_readability_flank"] == flank
    attempts = result["parent_readability_attempts"]
    assert attempts[-1]["depth"][role] == 10
    assert attempts[-2]["flank"] == flank - 1000
    assert [x["discriminating_reads"] for x in attempts[-1]["coverage"][role]] == [7, 3]
    assert len(result["child_sequence"]) == 460
    assert result["flank_recheck"]["C"]["specific"] == 6


@pytest.mark.parametrize("flank", [3000, 4000])
@pytest.mark.parametrize("mode", ["low_depth", "two_reads", "four_edits", "inherited"])
def test_intermediate_windows_preserve_gates(tmp_path, flank, mode):
    result = review_insertion(wide_readability_job(tmp_path, "M", flank, mode))
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    if mode == "inherited":
        assert result["parent_readability_flank"] == flank
        assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in result["audit_flags"]
    else:
        assert "PARENT_ALLELE_COVERAGE_UNRESOLVED" in result["audit_flags"]
        assert result["parent_readability_attempts"][-1]["flank"] == 5000
