import random

import pysam
import pytest

from minisv.trio_c3_only import group_calls, review_deletion


def fixture(tmp_path, parent_alt=False, short_child=False, chrom="chr1"):
    bases = random.Random(17).choices("ACGT", k=1000)
    sequence = "".join(bases)
    reference = tmp_path / "ref.fa"
    reference.write_text(f">{chrom}\n{sequence}\n")
    pysam.faidx(str(reference))
    bams = {}
    for role in ("C", "F", "M"):
        path = tmp_path / f"{role}.bam"
        with pysam.AlignmentFile(
            path, "wb", header={"SQ": [{"SN": chrom, "LN": 1000}]}
        ) as bam:
            for i in range(12):
                alt = (role == "C" and i < 5) or (parent_alt and role == "F" and i == 0)
                read = pysam.AlignedSegment()
                read.query_name = f"{role}{i}"
                read.reference_id = 0
                read.reference_start = 350 if short_child and role == "C" else 0
                read.mapping_quality = 60
                read.flag = 16 if i % 2 else 0
                if short_child and role == "C":
                    read.cigartuples = [(0, 200)]
                    aligned = sequence[350:550]
                elif alt:
                    read.cigartuples = [(0, 401), (2, 60), (0, 539)]
                    aligned = sequence[:401] + sequence[461:]
                else:
                    read.cigartuples = [(0, 1000)]
                    aligned = sequence
                read.query_sequence = aligned
                bam.write(read)
        pysam.index(str(path))
        bams[role] = str(path)
    return str(reference), bams


def calls(chrom="chr1"):
    return [
        dict(
            event_id=f"child.C3.{i}",
            sample="child",
            chrom=chrom,
            pos0=400,
            length=60,
            type="DEL",
            basis="REFERENCE",
            record_ids=[f"caller{i}"],
            compatible_local_event_ids=[],
        )
        for i in (1, 2)
    ]


def test_two_callers_become_one_high_confidence_event(tmp_path):
    groups = group_calls(calls())
    assert len(groups) == 1
    ref, bams = fixture(tmp_path)
    result = review_deletion((next(iter(groups.values())), ref, bams, 0.08, "family"))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE", result["flank_recheck"]
    assert result["c3_record_ids"] == ["caller1", "caller2"]
    assert result["flank_recheck"]["C"]["alt_specific"] == 5
    assert result["flank_recheck"]["F"]["ref_specific"] == 12


def test_duplicate_caller_ids_survive_local_reconciliation(tmp_path):
    ref, bams = fixture(tmp_path)
    rows = calls()
    rows[0]["compatible_local_event_ids"] = ["local.1"]
    [group] = group_calls(rows).values()
    result = review_deletion((group, ref, bams, 0.08, "family"))
    assert result["c3_record_ids"] == ["caller1", "caller2"]
    assert result["compatible_local_event_ids"] == ["local.1"]
    assert result["tier"] == "REVIEW_REQUIRED"


def test_nearby_imprecise_calls_remain_for_reconciliation(tmp_path):
    ref, bams = fixture(tmp_path)
    rows = calls()
    rows[1]["pos0"] += 4
    rows[1]["length"] -= 5
    groups = group_calls(rows)
    assert len(groups) == 2
    assert all("nearby_deletions" not in row for row in rows)
    for group in groups.values():
        result = review_deletion((group, ref, bams, 0.08, "family"))
        assert result["tier"] == "REVIEW_REQUIRED"
        assert "POSSIBLE_C3_DUPLICATE" in result["audit_flags"]


def test_parent_alt_support_prevents_high_confidence(tmp_path):
    ref, bams = fixture(tmp_path, parent_alt=True)
    result = review_deletion((calls(), ref, bams, 0.08, "family"))
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in result["audit_flags"]


def test_nonspanning_child_reads_do_not_count(tmp_path):
    ref, bams = fixture(tmp_path, short_child=True)
    result = review_deletion((calls(), ref, bams, 0.08, "family"))
    assert result["flank_recheck"]["C"]["depth"] == 0
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


def test_sex_chromosome_requires_ploidy_review(tmp_path):
    ref, bams = fixture(tmp_path, chrom="chrX")
    result = review_deletion((calls("chrX"), ref, bams, 0.08, "family"))
    assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    assert "PLOIDY_NOT_VALIDATED" in result["audit_flags"]


def test_concrete_deletion_must_match_reference(tmp_path):
    ref, bams = fixture(tmp_path)
    records = calls()
    records[0].update(ref="AC", alt="A")
    result = review_deletion((records, ref, bams, 0.08, "family"))
    assert "DELETION_REPRESENTATION_UNRESOLVED" in result["audit_flags"]


@pytest.mark.parametrize(
    "change", ["sample", "chrom", "type", "basis", "position", "length"]
)
def test_cannot_mix_deletion_jobs(tmp_path, change):
    ref, bams = fixture(tmp_path)
    rows = calls()
    field, value = {
        "sample": ("sample", "sibling"),
        "chrom": ("chrom", "chr2"),
        "type": ("type", "INS"),
        "basis": ("basis", "PARENT_ALLELE"),
        "position": ("pos0", 500),
        "length": ("length", 59),
    }[change]
    rows[1][field] = value
    with pytest.raises(ValueError, match="cluster"):
        review_deletion((rows, ref, bams, 0.08, "family"))


def test_deletion_target_tie_blocks_confidence(tmp_path):
    ref, bams = fixture(tmp_path)
    with pysam.FastaFile(ref) as source:
        seq = source.fetch("chr1")
    path = tmp_path / "partial.bam"
    with pysam.AlignmentFile(bams["M"]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for i, read in enumerate(src):
            if i == 0:
                read.query_sequence = seq[:401] + seq[431:]
                read.cigarstring = "401M30D569M"
            dst.write(read)
    pysam.index(str(path))
    bams["M"] = str(path)
    result = review_deletion((calls(), ref, bams, 0.08, "family"))
    assert result["flank_recheck"]["M"]["alt_specific"] == 0
    assert result["flank_recheck"]["M"]["target_names"] == ["M0"]
    assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in result["audit_flags"]


def test_deletion_length_boundaries():
    rows = [dict(calls()[0], length=n, pos0=n * 100) for n in [29, 30, 49, 50]]
    assert [key[-1] for key in group_calls(rows, minimum=30)] == [30, 49, 50]
    assert [key[-1] for key in group_calls(rows)] == [50]


@pytest.mark.parametrize("kind", ["DEL", "INS"])
@pytest.mark.parametrize(
    "problem",
    [
        "alias",
        "duplicate",
        "missing_seq",
        "mapq",
        "low_depth",
        "one_strand",
        "wrong_sample",
        "edge",
        "rate",
    ],
)
def test_shared_trio_evidence_gates(tmp_path, kind, problem):
    if kind == "DEL":
        job = [calls(), *fixture(tmp_path), 0.08, "family"]
        review = review_deletion
    else:
        from minisv.trio_insertion import review_insertion
        from tests.test_trio_insertion import fixture as insertion

        job = list(insertion(tmp_path))
        review = review_insertion
    bams = job[2]
    if problem == "alias":
        alias = tmp_path / "alias.bam"
        alias.hardlink_to(bams["M"])
        bams["F"] = str(alias)
        with pytest.raises(ValueError, match="Distinct BAM"):
            review(job)
        return
    if problem == "rate":
        job[-2] = float("nan")
        with pytest.raises(ValueError, match="error rate"):
            review(job)
        return
    if problem == "edge":
        for row in job[0] if kind == "DEL" else [job[0]]:
            row["pos0"] = 10
        assert "REFERENCE_INTERVAL_UNAVAILABLE" in review(job)["audit_flags"]
        return
    role = "M" if problem == "low_depth" else "C"
    path = tmp_path / "changed.bam"
    with pysam.AlignmentFile(bams[role]) as src:
        header = src.header.to_dict()
        if problem == "wrong_sample":
            header["RG"] = [dict(ID="rg", SM="sibling")]
        with pysam.AlignmentFile(path, "wb", header=header) as dst:
            for i, read in enumerate(src):
                if problem == "low_depth" and i >= 9:
                    break
                if problem == "missing_seq":
                    read.query_sequence = None
                elif problem == "mapq":
                    read.mapping_quality = 255
                elif problem == "duplicate":
                    dst.write(read)
                elif problem == "one_strand":
                    read.flag = 0
                dst.write(read)
    pysam.index(str(path))
    bams[role] = str(path)
    if problem == "wrong_sample":
        with pytest.raises(ValueError, match="sample mismatch"):
            review(job)
        return
    result = review(job)
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"
    if problem == "low_depth":
        assert "PARENT_FLANK_DEPTH_LT_MIN" in result["audit_flags"]
    elif problem == "one_strand":
        assert "SINGLE_STRAND_SUPPORT" in result["audit_flags"]
    else:
        assert result["flank_recheck"]["C"]["depth"] == 0


def test_concrete_deletion_matches_and_preserves_input_bytes(tmp_path):
    ref, bams = fixture(tmp_path)
    with pysam.FastaFile(ref) as fasta:
        allele = fasta.fetch("chr1", 400, 461)
    rows = calls()
    rows[0].update(ref=allele, alt=allele[0])
    before = {p.name: p.read_bytes() for p in tmp_path.iterdir()}
    result = review_deletion((rows, ref, bams, 0.08, "family"))
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["delta"] == -60
    assert {p.name: p.read_bytes() for p in tmp_path.iterdir()} == before


def rewrite_reads(bams, role, root, change):
    path = root / f"{role}.changed.bam"
    with pysam.AlignmentFile(bams[role]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for i, read in enumerate(src):
            change(i, read)
            dst.write(read)
    pysam.index(str(path))
    bams[role] = str(path)


def concrete_call(row, sequence, start, end):
    return dict(
        row,
        pos0=start - 1,
        length=end - start,
        ref=sequence[start - 1 : end],
        alt=sequence[start - 1],
    )


@pytest.mark.parametrize(
    "mode",
    ["exact", "substitution", "unresolved", "minority", "reference", "insertion_only"],
)
def test_neighboring_insertion_cannot_hide_inherited_deletion(tmp_path, mode):
    ref, bams = fixture(tmp_path)
    with pysam.FastaFile(ref) as fasta:
        seq = fasta.fetch("chr1")
    insert = "".join(random.Random(24).choices("ACGT", k=34))

    def change(i, read):
        read.set_tag("PS", 100)
        read.set_tag("HP", 1 if i < 6 else 2)
        read.query_sequence, read.cigarstring = seq, "1000M"
        if i < 6 or (read.query_name.startswith("F") and mode == "reference"):
            return
        if read.query_name.startswith("F") and mode == "insertion_only":
            read.query_sequence = seq[:280] + insert + seq[280:]
            read.cigarstring = "280M34I720M"
            return
        if read.query_name.startswith("F") and mode == "minority" and i != 6:
            return
        allele = seq[:280] + insert + seq[280:401] + seq[461:]
        if read.query_name.startswith("F") and mode in (
            "substitution",
            "unresolved",
            "minority",
        ):
            offset = 490 + 7 * i
            allele = (
                allele[:offset]
                + ("G" if allele[offset] == "A" else "A")
                + allele[offset + 1 :]
            )
            if mode in ("unresolved", "minority"):
                allele = allele[:400] + "T" * 30 + allele[430:]
        read.query_sequence, read.cigarstring = allele, "280M34I121M60D539M"

    for role in ("C", "F"):
        rewrite_reads(bams, role, tmp_path, change)
    call = concrete_call(calls()[0], seq, 401, 461)
    result = review_deletion(([call], ref, bams, 0.08, "family"))
    father = result["flank_recheck"]["F"]
    assert result["flank_recheck"]["C"]["alt_specific"] == 6
    assert father["depth"] == 12
    if mode in ("reference", "insertion_only"):
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    elif mode == "minority":
        assert father["informative_depth"] == 11
        assert father["unresolved_target_names"] == ["F6"]
        assert result["tier"] == "REVIEW_REQUIRED"
        assert "PARENT_DELETION_SIGNAL_UNRESOLVED" in result["audit_flags"]
    elif mode == "unresolved":
        assert result["tier"] == "REVIEW_REQUIRED"
        assert "PARENT_INFORMATIVE_DEPTH_LT_MIN" in result["audit_flags"]
        assert father["informative_depth"] == 6
    else:
        assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        assert father["target_names"] == [f"F{i}" for i in range(6, 12)]
        assert father["breakpoint_target_names"] == (
            father["target_names"] if mode == "substitution" else []
        )


@pytest.mark.parametrize("linked", [False, True])
def test_two_distinct_child_alleles_are_reviewed_separately(tmp_path, linked):
    ref, bams = fixture(tmp_path)
    with pysam.FastaFile(ref) as fasta:
        seq = fasta.fetch("chr1")
    intervals = [(401, 601), (421, 581)]

    def change(i, read):
        hp = i // 6
        start, end = intervals[hp]
        read.set_tag("HP", hp + 1)
        read.set_tag("PS", 100)
        read.query_sequence = seq[:start] + seq[end:]
        read.cigarstring = f"{start}M{end-start}D{len(seq)-end}M"

    rewrite_reads(bams, "C", tmp_path, change)
    rows = [concrete_call(row, seq, *span) for row, span in zip(calls(), intervals)]
    if linked:
        rows[0]["compatible_local_event_ids"] = ["local.A"]
    groups = group_calls(reversed(rows))
    assert len(groups) == 2
    for i, row in enumerate(rows):
        group = groups["child", "chr1", row["pos0"], row["length"]]
        result = review_deletion((group, ref, bams, 0.08, "family"))
        assert result["c3_record_ids"] == row["record_ids"]
        assert result["flank_recheck"]["C"]["alt_names"] == [
            f"C{j}" for j in range(i * 6, (i + 1) * 6)
        ]
        assert result["compatible_local_event_ids"] == row["compatible_local_event_ids"]
        assert (
            result["distinct_child_names"] == result["flank_recheck"]["C"]["alt_names"]
        )
        assert result["tier"] == (
            "REVIEW_REQUIRED" if linked and i == 0 else "HIGH_CONFIDENCE_CANDIDATE"
        )


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize(
    "mode",
    [
        "unphased",
        "one",
        "both",
        "no_ps",
        "split_blocks",
        "sparse",
        "three",
        "invalid_hp",
    ],
)
def test_parental_haplotype_coverage(tmp_path, role, mode):
    ref, bams = fixture(tmp_path)

    def change(i, read):
        if (
            mode == "unphased"
            or (mode == "sparse" and i >= 2)
            or (mode == "three" and i >= 3)
        ):
            return
        read.set_tag("HP", 2 if i >= 6 and mode in ("both", "split_blocks") else 1)
        if mode == "invalid_hp":
            read.set_tag("HP", 1.0)
        if mode != "no_ps":
            read.set_tag("PS", 200 if mode == "split_blocks" and i >= 6 else 100)

    rewrite_reads(bams, role, tmp_path, change)
    result = review_deletion((calls(), ref, bams, 0.08, "family"))
    if mode in ("one", "split_blocks", "three"):
        assert result["tier"] == "REVIEW_REQUIRED"
        assert result["audit_flags"] == ["PARENT_HAPLOTYPE_COVERAGE_UNRESOLVED"]
    else:
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"


def test_compatibility_across_different_baselines_does_not_remove_c3_event(tmp_path):
    from minisv.trio_finalize import related

    ref, bams = fixture(tmp_path)
    with pysam.FastaFile(ref) as fasta:
        row = concrete_call(calls()[0], fasta.fetch("chr1"), 401, 601)
    row.update(overlapping_local_loci=["tr"], records=[dict(names=["C0", "C1", "C2"])])
    local = dict(
        sample="child",
        trid="tr",
        type="DEL",
        chrom="chr1",
        delta=-100,
        evidence={"0.08": dict(novel_read_names={"C": ["C0", "C1"]})},
    )
    assert related(row, local)
    row["compatible_local_event_ids"] = ["local.1"]
    [group] = group_calls([row]).values()
    result = review_deletion((group, ref, bams, 0.08, "family"))
    assert "POSSIBLE_LOCAL_DUPLICATE" in result["audit_flags"]
    assert result["compatible_local_event_ids"] == ["local.1"]
    assert result["tier"] != "HIGH_CONFIDENCE_CANDIDATE"


def test_shifted_repeat_alleles_are_retained_without_double_promotion(tmp_path):
    ref, bams = fixture(tmp_path)
    rows = calls()
    rows[1]["pos0"] += 1
    # Deleting [401,461) or [402,462) gives the same product if bases 401
    # and 461 are identical. There is no way to assign the shared support.
    with pysam.FastaFile(ref) as source:
        seq = source.fetch("chr1")
    seq = seq[:461] + seq[401] + seq[462:]
    (tmp_path / "ref.fa").write_text(">chr1\n" + seq + "\n")
    pysam.faidx(ref)

    def change(i, read):
        if read.query_name.startswith("C") and i < 5:
            read.query_sequence = seq[:401] + seq[461:]
        else:
            read.query_sequence = seq

    for role in "CFM":
        rewrite_reads(bams, role, tmp_path, change)
    groups = group_calls(rows)
    assert len(groups) == 2
    for group in groups.values():
        result = review_deletion((group, ref, bams, 0.08, "family"))
        assert result["flank_recheck"]["C"]["alt_specific"] == 5
        assert result["distinct_child_names"] == []
        assert result["tier"] == "REVIEW_REQUIRED"


def indexed_trio(tmp_path, seq, molecules):
    """Write sorted indexed BAMs. Each tuple is (name, start, CIGAR, SEQ)."""
    ref = tmp_path / "genome.fa"
    ref.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref))
    bams = {}
    for role in "CFM":
        path = tmp_path / f"{role}.indexed.bam"
        with pysam.AlignmentFile(
            path, "wb", header={"SQ": [{"SN": "chr1", "LN": len(seq)}]}
        ) as dst:
            for i, (name, start, cigar, bases) in enumerate(
                sorted(molecules[role], key=lambda m: m[1])
            ):
                read = pysam.AlignedSegment()
                read.query_name = name
                read.reference_id = 0
                read.reference_start = start
                read.flag = 16 if i % 2 else 0
                read.mapping_quality = 60
                read.query_sequence = bases
                read.cigarstring = cigar
                dst.write(read)
        pysam.index(str(path))
        bams[role] = str(path)
    return str(ref), bams


def add_junction_read(job, tmp_path, role, side, flank, phased, *, insertion=""):
    ref, bams = job[1:3]
    with pysam.FastaFile(ref) as fasta:
        seq = fasta.fetch("chr1")
    start = 401
    end = start if insertion else start + 60
    left, right = (flank, 250) if side == "left" else (250, flank)
    gap = f"{len(insertion)}I" if insertion else "60D"
    path = tmp_path / "carrier.bam"
    with pysam.AlignmentFile(bams[role]) as src, pysam.AlignmentFile(
        path, "wb", template=src
    ) as dst:
        for i, read in enumerate(src):
            if phased:
                read.set_tag("HP", 1 + i % 2)
                read.set_tag("PS", 100)
            dst.write(read)
        read.query_name = "carrier"
        read.reference_start = start - left
        read.query_sequence = (
            seq[start - left : start] + insertion + seq[end : end + right]
        )
        read.cigarstring = f"{left}M{gap}{right}M"
        dst.write(read)
    pysam.index(str(path))
    bams[role] = str(path)


def assert_junction(result, role, flank):
    support = result["flank_recheck"][role]
    assert support["depth"] == 12 + (flank == 200)
    if flank == 200:
        assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
        assert "PARENT_TARGET_AFTER_FLANK_RECHECK" in result["audit_flags"]
    elif flank >= 50:
        assert result["tier"] == "REVIEW_REQUIRED"
        assert "SHORT_JUNCTION_PARENT_SUPPORT" in result["audit_flags"]
    else:
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    audit = result["parent_placement_check"][role]
    assert audit["short_names"] == (["carrier"] if 50 <= flank < 200 else [])
    assert audit["full_names"] == (["carrier"] if flank == 200 else [])
    assert audit["status"] == ("MATCH" if flank >= 50 else "NEGATIVE")


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("side", ["left", "right"])
@pytest.mark.parametrize("flank", [49, 50, 199, 200])
@pytest.mark.parametrize("phased", [False, True])
def test_independent_deletion_junction(tmp_path, role, side, flank, phased):
    job = (calls(), *fixture(tmp_path), 0.08, "family")
    add_junction_read(job, tmp_path, role, side, flank, phased)
    result = review_deletion(job)
    assert_junction(result, role, flank)
    assert result["flank_recheck"][role]["informative_depth"] == 12 + (flank == 200)


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("start,other", [(1450, 1750), (1750, 1450)])
@pytest.mark.parametrize(
    "mode", ["shifted", "one_error", "same", "reference", "unrelated"]
)
def test_shifted_deletion_in_repeat(tmp_path, role, start, other, mode):
    rng = random.Random(42)
    seq = (
        "".join(rng.choices("ACGT", k=850))
        + "ACG" * 400
        + "".join(rng.choices("ACGT", k=950))
    )
    allele = seq[:start] + seq[start + 60 :]
    assert allele == seq[:other] + seq[other + 60 :]
    reads = {}
    for sample in "CFM":
        reads[sample] = []
        for i in range(12):
            item = (f"{sample}{i}", 0, "3000M", seq)
            if i < 6 and (sample == "C" or (sample == role and mode != "reference")):
                pos = (
                    start
                    if sample == "C" or mode == "same"
                    else (2200 if mode == "unrelated" else other)
                )
                item = (
                    item[0],
                    0,
                    f"{pos}M60D{2940-pos}M",
                    seq[:pos] + seq[pos + 60 :],
                )
                if sample == role and mode == "one_error":
                    bases = item[3]
                    index = 1610
                    base = "C" if bases[index] == "A" else "A"
                    item = (*item[:3], bases[:index] + base + bases[index + 1 :])
            reads[sample].append(item)
    call = concrete_call(calls()[0], seq, start, start + 60)
    result = review_deletion(
        ([call], *indexed_trio(tmp_path, seq, reads), 0.08, "family")
    )
    if mode in ("shifted", "one_error"):
        assert result["tier"] == "REVIEW_REQUIRED"
        assert "SHIFTED_PARENT_SUPPORT" in result["audit_flags"]
        assert result["parent_placement_check"][role]["shifted_names"] == [
            f"{role}{i}" for i in range(6)
        ]
        assert result["flank_recheck"][role]["ref_specific"] == 6
    elif mode == "same":
        assert result["tier"] == "INSUFFICIENT_OR_CONFLICTING_EVIDENCE"
    else:
        assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"


@pytest.mark.parametrize("role", ["F", "M"])
@pytest.mark.parametrize("upstream", [True, False])
def test_shared_distant_gap_is_not_the_target(tmp_path, role, upstream):
    # The same 96 bp deletion in child and parent can make the two reads
    # closer than parent vs REF, although only the child has the target.
    seq = "".join(random.Random(112).choices("ACGT", k=5000))
    start, other = (3100, 500) if upstream else (500, 3100)
    reads = {sample: [] for sample in "CFM"}
    for sample in reads:
        for i in range(12):
            cuts = []
            if i < 6 and sample in ("C", role):
                cuts.append((other, 96))
                if sample == "C":
                    cuts.append((start, 60))
            pos, cigar, bases = 0, "", ""
            for at, length in sorted(cuts):
                cigar += f"{at-pos}M{length}D"
                bases += seq[pos:at]
                pos = at + length
            reads[sample].append(
                (f"{sample}{i}", 0, cigar + f"{len(seq)-pos}M", bases + seq[pos:])
            )
    call = concrete_call(calls()[0], seq, start, start + 60)
    result = review_deletion(
        ([call], *indexed_trio(tmp_path, seq, reads), 0.08, "family")
    )
    assert result["tier"] == "HIGH_CONFIDENCE_CANDIDATE"
    assert result["parent_placement_check"][role]["status"] == "NEGATIVE"
