"""Opt-in re-projection of ambiguous ordinary INS using parental evidence only."""
import hashlib
import os
import re
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

import edlib

from .trio_anchors import load_catalog, reference_signature
from .trio_c3_only import indexed_fasta
from .trio_insertion import (
    project_target,
    reverse_complement,
    spanning_placements,
    valid_projection,
)
from .trio_locus import query_interval
from .trio_parent_placement import unique_reads
from .trio_phase_tags import phase_pair
from .trio_repeat_alleles import Hold, molecule_id, require, shifts, unique
from .trio_repeat_review import _parent_junctions, review_f05

CORE = 1000
WIDE = 6000
DNA = set("ACGT")
SLOTS = ("F0", "F1", "M0", "M1")


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def segment(f, fa, left, right, x, length):
    require(
        valid_projection(f, length)
        and int(f[7]) <= left < x < right <= int(f[8])
        and f[0] in fa.references
        and fa.get_reference_length(f[0]) == int(f[1]),
        "BAD_PROJECTION",
    )
    i, j, k = (project_target(f, t) for t in (left, x, right))
    require(None not in (i, j, k) and i < j < k, "BOUNDARY_GAP")
    if f[4] == "+":
        s = fa.fetch(f[0], int(f[2]) + i, int(f[2]) + k).upper()
    else:
        s = reverse_complement(fa.fetch(f[0], int(f[3]) - k, int(f[3]) - i).upper())
    require(len(s) == k - i and not set(s) - DNA, "NON_ACGT")
    return s, j - i


def reference_keys(ref, catalog, chrom, x):
    require(
        all(catalog.get(k) == v for k, v in reference_signature(ref).items()),
        "STALE_CENSUS",
    )
    pair = []
    with indexed_fasta(ref) as fa:
        length = fa.get_reference_length(chrom)
        require(WIDE <= x <= length - WIDE, "EDGE")
        for side in (-1, 1):
            candidates = []
            for n in range(250, 951, 50):
                z = x + side * n
                k = fa.fetch(chrom, z - 15, z + 16).upper()
                if catalog["counts"].get(k) == 1:
                    candidates.append((n, k))
            require(
                len(candidates) >= 2 and candidates[-1][0] - candidates[0][0] >= 100,
                "NONUNIQUE_FLANK",
            )
            pair.append([candidates[0][1], candidates[-1][1]])
    return pair, length


def signatures(a, b):
    # Separate clusters of sequence differences. Require exact allele-specific
    # 31-mers on both templates; one local indel cannot yield multiple votes.
    al = edlib.align(a, b, task="path", k=int(0.02 * max(len(a), len(b))))
    require(al["editDistance"] > 0, "INCOMPATIBLE_PATHS")
    i = j = 0
    marks = []
    for count, op in re.findall(r"(\d+)([=XID])", al["cigar"]):
        n = int(count)
        if (
            op != "="
            and min(i, j) >= 15
            and (not marks or min(i - marks[-1][0], j - marks[-1][1]) >= 100)
        ):
            t, u = a[i - 15 : i + 16], b[j - 15 : j + 16]
            if (
                len(t) == len(u) == 31
                and unique(a, t) is not None
                and unique(b, u) is not None
                and t not in b
                and u not in a
            ):
                marks.append((i, j, t, u))
        i += n if op != "D" else 0
        j += n if op != "I" else 0
    require(len(marks) >= 2, "FEW_MARKERS")
    return marks


def phase(bam, chrom, x, models, keys, common, report):
    a, b = models
    marks = signatures(a[0], b[0])
    report["marker_offsets"] = [p - a[1] for p, _, _, _ in marks]
    data = unique_reads(bam, chrom, x - CORE, x + CORE)
    seen = Counter(molecule_id(n) for n in data)
    obs = defaultdict(Counter)
    for name, r in data.items():
        tag = phase_pair(r)
        if seen[molecule_id(name)] != 1 or r.mapping_quality < 30 or not tag:
            continue
        lo, hi = query_interval(r, x - CORE, x + CORE, 0)
        if r.is_reverse:
            lo, hi = r.query_length - hi, r.query_length - lo
        s = r.query_sequence.upper()
        core = s[lo:hi]
        if any(unique(core, k) is None for pair in keys for k in pair):
            continue
        if edlib.align(core, common, k=int(0.02 * len(core)))["editDistance"] < 0:
            continue
        # Match markers at their offsets from the projected junction. A
        # second occurrence elsewhere on a long read cannot vote here.
        cut = query_interval(r, x, x, 0)
        if cut is None or cut[0] != cut[1]:
            continue
        pivot = (
            r.query_length - cut[0] if r.is_reverse else cut[0]
        ) - r.query_alignment_start
        aligned = s[r.query_alignment_start : r.query_alignment_end]
        votes = Counter()
        for i, j, t, u in marks:
            for idx, (word, offset) in enumerate(((t, i - a[1]), (u, j - b[1]))):
                pos = unique(aligned, word)
                if pos is not None and abs(pos + 15 - pivot - offset) <= 0.02 * abs(
                    offset
                ):
                    votes[idx] += 1
        if len(votes) != 1 or sum(votes.values()) < 2:
            continue
        hp, ps = tag
        obs[ps][hp, next(iter(votes)), int(r.is_reverse)] += 1
    block = []
    for ps, counts in obs.items():
        for order in [(0, 1), (1, 0)]:
            supports = [
                [counts[hp, j, k] for k in (0, 1)] for hp, j in enumerate(order, 1)
            ]
            n = sum(map(sum, supports))
            if (
                min(map(sum, supports)) >= 3
                and min(map(min, supports)) >= 1
                and n >= 10
            ):
                require(n == sum(counts.values()), "CONFLICTING_PHASE")
                block.append((ps, order, supports))
    require(len(block) == 1, "NO_UNIQUE_PHASE_BLOCK")
    ps, order, supports = block[0]
    report.update(phase_set=ps, hp_strands=supports)
    return order


def resolve_parent(role, sp, raw, chrom, x, bam, keys, length, report):
    pair = [role + "0", role + "1"]
    records = [(k, f) for k in pair for f in raw[k]]
    require(len(records) <= 16, "EXCESS_MULTIPLICITY")

    def borders(f):
        return max(x - WIDE, int(f[7])), min(x + WIDE, int(f[8]))

    require(
        all(int(f[7]) <= x - CORE and int(f[8]) >= x + CORE for k, f in records),
        "SHORT_CORE",
    )
    wide = [(k, f) for k, f in records if borders(f) == (x - WIDE, x + WIDE)]
    require(set(k for k, f in wide) == set(pair), "LONG_PATH_GAP")
    core = set()
    groups = defaultdict(list)
    partial = []
    for k, f in records:
        with indexed_fasta(sp[k]["fasta"]) as fa:
            core.add(segment(f, fa, x - CORE, x + CORE, x, length))
            require(len(core) == 1, "CORE_DISAGREEMENT")
            s, cut = segment(f, fa, *borders(f), x, length)
            if borders(f) == (x - WIDE, x + WIDE):
                groups[(s, cut)].append((k, f))
            else:
                partial.append((s, cut))
    require(len(groups) == 2, "NOT_TWO_LONG_PATHS")
    models = sorted(groups)
    for seq, at in partial:
        require(
            any(i >= at and t[i - at : i - at + len(seq)] == seq for t, i in models),
            "SHORT_PATH_CONFLICT",
        )
    common, junction = next(iter(core))
    for side, arr in enumerate(keys):
        for key in arr:
            require(
                unique(common, key) is not None
                and (common.index(key) < junction) == (side == 0),
                "MISSING_ANCHOR",
            )
    report.update(
        core_sha256=digest(common),
        partial=len(partial),
        long_counts=[len(groups[t]) for t in models],
        long_sha256=[digest(t) for t, i in models],
    )
    order = phase(bam, chrom, x, models, keys, common, report)
    # Choose storage slots only after resolving the two biological sequences.
    # Either order must use independent contigs from different source files.
    for perm in [pair, pair[::-1]]:
        selected = {}
        for hp, idx in enumerate(order):
            k = perm[hp]
            same = [f for key, f in groups[models[idx]] if key == k]
            if same:
                selected[k] = min(same, key=lambda f: (-int(f[11]), f[0], int(f[2])))
        if len(selected) == 2 and not Path(sp[pair[0]]["fasta"]).samefile(
            sp[pair[1]]["fasta"]
        ):
            report.update(hp_slots=perm, hp_contigs=[selected[k][0] for k in perm])
            return selected
    raise Hold("NO_DISTINCT_SOURCE_PAIR")


def resolve(sp, reference, bams, chrom, x, catalog, report, raw=None):
    require(chrom.removeprefix("chr") in {str(i) for i in range(1, 23)}, "PLOIDY")
    require(sp and set(sp) == set(SLOTS), "MISSING_SLOT")
    if raw is None:
        raw = {
            k: list(spanning_placements(sp[k], chrom, x - 200, x + 200)) for k in SLOTS
        }
    report["counts"] = {k: len(raw[k]) for k in SLOTS}
    require(all(raw.values()), "GAP")
    require(max(map(len, raw.values())) > 1, "NO_MULTIPLE_PATH")
    keys, length = reference_keys(reference, catalog, chrom, x)
    report["anchor_hashes"] = [digest(k) for pair in keys for k in pair]
    selected = {}
    for role in "FM":
        if max(len(raw[role + i]) for i in "01") == 1:
            continue
        report[role] = {}
        selected.update(
            resolve_parent(
                role, sp, raw, chrom, x, bams[role], keys, length, report[role]
            )
        )
    return selected


def exact_junction(call, event, bams, report=None):
    """Independent veto on the newly promoted allele and both junctions."""
    from .trio_c3_only import spanning_reads
    from .trio_insertion import _project_path

    x = event["start"]
    insert = call["alt"][len(call["ref"]) :].upper()
    ref = event["reference_allele"]
    backgrounds = {(ref, 200)}
    specific = set(event["flank_recheck"]["C"]["specific_names"])
    records = [
        (r.get("id"), specific.intersection(r["names"]))
        for r in call.get("records", [])
    ]
    for k, origin in event["assembly_projection"].items():
        path = _project_path(origin, event["chrom"], x - 200, x + 200, x, None)
        if path is None or path[0] != event["parent_paths"][k]:
            return {}, False
        seq, at, _ = path
        if min(at, len(seq) - at) < 31:
            return {}, False
        backgrounds.add((seq, at))

    def supports(row, seq, at):
        # Require the two exact junctions and the original separation margin
        # on one template, not just a substring found elsewhere in the read.
        observed = row["sequence"]
        motif = seq[at - 31 : at] + insert + seq[at : at + 31]
        pos = unique(observed, motif)
        if pos is None:
            return False
        loss = (
            edlib.align(observed[:pos], seq[: at - 31])["editDistance"]
            + edlib.align(observed[pos + len(motif) :], seq[at + 31 :])["editDistance"]
        )
        return loss <= 0.08 * len(observed) and all(
            edlib.align(observed, s, k=loss + 9)["editDistance"] == -1
            for s in event["parent_paths"].values()
        )

    evidence = {}
    for role in "CFM":
        rows = spanning_reads(bams[role], event["chrom"], x - 200, x + 200)
        counts = Counter(molecule_id(r["name"]) for r in rows)
        if role == "C":
            # A single background and a single source record must independently pass.
            candidates = []
            for source, eligible in records:
                for seq, at in sorted(backgrounds):
                    selected = [
                        r
                        for r in rows
                        if r["name"] in eligible
                        and counts[molecule_id(r["name"])] == 1
                        and supports(r, seq, at)
                    ]
                    score = (len({r["reverse"] for r in selected}) == 2, len(selected))
                    candidates.append((score, source, seq, at, selected))
            if not candidates:
                return {}, False
            _, source, seq, at, matching = max(candidates, key=lambda item: item[0])
            if report is not None:
                report["exact_child_support"] = dict(
                    record=source,
                    background_sha256=digest(seq),
                    cut=at,
                    names=sorted(r["name"] for r in matching),
                )
        else:
            matching = [
                r
                for r in rows
                if any(
                    seq[at - 31 : at] + insert + seq[at : at + 31] in r["sequence"]
                    for seq, at in backgrounds
                )
            ]
        evidence[role] = [
            sum(r["reverse"] == k for r in matching) for k in (False, True)
        ]
    return evidence, (
        min(evidence["C"]) > 0
        and sum(evidence["C"]) >= 3
        and not any(evidence["F"] + evidence["M"])
    )


def selected_paths(sp, chosen, root, event_id):
    """Concurrent representations may share only identical, complete PAF rows."""
    projection = dict(sp)
    folder = Path(root) / digest(event_id)
    require(not Path(root).is_symlink() and not folder.is_symlink(), "STALE_PROJECTION")
    folder.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=folder) as tmp:
        for key, row in chosen.items():
            text = "\t".join(row) + "\n"
            path = folder / (key + ".paf")
            stage = Path(tmp) / path.name
            stage.write_text(text)
            try:
                os.link(stage, path)
            except FileExistsError:
                require(
                    not path.is_symlink()
                    and path.is_file()
                    and path.read_bytes() == stage.read_bytes(),
                    "STALE_PROJECTION",
                )
            projection[key] = dict(sp[key], paf=str(path.resolve()))
    return projection


def _reference_sources(call):
    for record in call.get("records", ()):
        info = record.get("info", {})
        if (
            info.get("TRID")
            or info.get("SVLEN_SOURCE", "REFERENCE") != "REFERENCE"
            or info.get("DELTA_BASIS", "REFERENCE") != "REFERENCE"
            or not re.fullmatch(r"[+]?[0-9]+", str(info.get("SVLEN", call["length"])))
            or int(info.get("SVLEN", call["length"])) != call["length"]
        ):
            return False
    return True


def family_insertions(calls):
    """Index concrete sibling observations once, without pooling their support."""
    sites = defaultdict(set)
    for c in calls:
        ref, alt = c["ref"].upper(), c["alt"].upper()
        if (
            alt.startswith(ref)
            and len(alt) - len(ref) == c["length"]
            and not set(alt) - DNA
        ):
            sites[c["chrom"], c["pos0"] + len(ref), alt[len(ref) :]].add(c["sample"])
    return dict(sites)


def _check_siblings(e, sites, report):
    expanded = e["child_sequence"]
    others = set()
    for i in shifts(e["reference_allele"], expanded):
        key = (e["chrom"], e["start"] - 200 + i, expanded[i : i + e["delta"]])
        others.update(sites.get(key, ()))
    others.discard(e["sample"])
    if others:
        report["same_sequence_siblings"] = sorted(others)
        raise Hold("SHARED_SIBLING_ALLELE")


def review_mp(job, local, catalog_path, root, *, sites=None):
    """No rescue of input, coverage, parent-target or other review failures."""
    original = review_f05(job, local)
    if (
        original["audit_flags"] != ["PARENT_ASSEMBLY_PATH_UNRESOLVED"]
        or original["delta"] < 50
        or job[0].get("compatible_local_event_ids")
        or job[0].get("overlapping_local_loci")
        or job[0].get("retry_local_overlap")
        or job[0].get("same_sequence_siblings")
        or not _reference_sources(job[0])
        or job[0].get("audit_flags")
        or job[0].get("family_id", job[5]) != job[5]
        or job[4] != 0.08
    ):
        return original
    call, ref, bams, sp, rate, family = job
    report = {
        "status": "HOLD",
        "previous_tier": original["tier"],
        "previous_flags": list(original["audit_flags"]),
    }
    original["path_resolution"] = report
    try:
        catalog = load_catalog(catalog_path, ref)
        chosen = resolve(
            sp, ref, bams, call["chrom"], original["start"], catalog, report
        )
        projection = selected_paths(sp, chosen, root, original["event_id"])
        updated = review_f05((call, ref, bams, projection, rate, family), local)
        if updated["tier"] == "HIGH_CONFIDENCE_CANDIDATE":
            if sites:
                _check_siblings(updated, sites, report)
            _parent_junctions(updated, ref, bams, projection, rate, report)
            evidence, ok = exact_junction(call, updated, bams, report)
            report["exact_junction"] = evidence
            require(ok, "NO_EXACT_JUNCTION")
    except Hold as exc:
        report["reason"] = str(exc)
        return original
    report["status"] = "PHASED"
    updated["path_resolution"] = report
    return updated
