"""Genotype one native TR locus directly from the trio BAMs."""
from collections import Counter

import pysam

from .trio_c3_only import indexed_fasta
from .trio_tr_adaptive import models
from .trio_tr_consensus import (
    anchored_core,
    bimodal,
    consensus,
    feature,
    fit_group,
    phase_pair,
    representative,
    strand_consensus,
)
from .trio_tr_reads import observations, project, usable_alignment
from .trio_tr_resolution import resolve


def groups(rows, events):
    supplement = []
    used = set()
    for t in events:
        match = set(t["names"])
        if t["route"] == "supplement" and not match & used:
            group = [r for r in rows if r.name in match]
            if not (len(group) == len(match) >= 2):
                raise ValueError(
                    "provider: invalid input, expected len(group)==len(match)>=2"
                )
            supplement.append(group)
            used.update(match)
    main = [g.reads for g in models([r for r in rows if r.name not in used])]
    return main + supplement


def split_phase(g):
    ps = Counter((r.ps, r.hp) for r in g if r.ps is not None and r.hp in (1, 2))
    choices = [
        (min(ps[p, 1], ps[p, 2]), p)
        for p, h in ps
        if h == 1 and min(ps[p, 1], ps[p, 2]) >= 2
    ]
    if not choices:
        return [g]
    p = max(choices)[1]
    return [[r for r in g if r.ps == p and r.hp == h] for h in [1, 2]]


def genotype(reference_path, bam_path, sample, chrom, start, end, calls, *, parent):
    with indexed_fasta(reference_path) as ref, pysam.AlignmentFile(
        bam_path, require_index=True
    ) as bam:
        reference = ref.fetch(chrom, start - 1, end).upper()
        rows = observations(bam, ref, chrom, start, end)
        if not parent:
            observed = {r.name for r in rows}
            if any(not observed.issuperset(t["names"]) for t in calls):
                raise ValueError(
                    f"{sample} {chrom}:{start}-{end} native support does not match BAM"
                )
        phased = phase_pair(rows)
        gs = phased or groups(rows, [] if parent else calls)
        n = 1 if phased else len(gs)
        if not phased and n == 1:
            gs = split_phase(gs[0])
        rescued = False
        if not parent and len(gs) != 2:
            pair = bimodal(rows)
            if pair:
                gs = pair
                n = 2
                rescued = True
        members = {r.name for g in gs for r in g}
        core = {}
        changes = 0
        left = ref.fetch(chrom, max(0, start - 200), start).upper()
        right = ref.fetch(chrom, end, end + 200).upper()
        for r in bam.fetch(chrom, start, end):
            if r.query_name not in members or not usable_alignment(r, start, end):
                continue
            lo, hi = project(r, start, end)
            x, y = project(r, start - 32, end + 32)
            if not any(
                t.name == r.query_name and t.seq == r.query_sequence[x:y] for t in rows
            ):
                continue
            if r.query_name in core:
                raise ValueError("Duplicate primary read in native allele model")
            core[r.query_name] = r.query_sequence[lo:hi].upper()
            if r.reference_start <= start - 200 and r.reference_end >= end + 200:
                u, v = project(r, start - 200, end + 200)
                value = anchored_core(
                    r.query_sequence[u:v].upper(), left, right, lo - u, hi - u
                )
                changes += int(value != core[r.query_name])
                core[r.query_name] = value
        diag = {"decision": "unchanged"}
        if not phased and len(gs) == 1 and gs[0] and len(core) == len(rows):
            g = gs[0]
            seed = core[representative(g, core)]
            single = consensus(g, core, seed) if seed else ""

            def confirm(sequence):
                # No parental assembly evidence in the frozen reads-only path.
                return []

            gs, diag = resolve(
                rows, gs, core, single, bam, chrom, start, end, parent, confirm
            )
            if len(gs) == 2:
                n = 2
    chosen = [representative(g, core) for g in gs]
    seqs = [consensus(g, core, core[name]) for g, name in zip(gs, chosen) if core[name]]
    changes_by_strand = 0
    if len(gs) == len(seqs) == 2:
        adjusted = [strand_consensus(g, core, x) for g, x in zip(gs, seqs)]
        changes_by_strand = sum(x != y for x, y in zip(seqs, adjusted))
        seqs = adjusted
    eligible = sum(feature(x) == "R" and 60 <= len(x) <= 4096 for x in seqs)
    tuned = 0
    if len(gs) == len(seqs) == 2:
        refined = [fit_group(g, core, x) for g, x in zip(gs, seqs)]
        tuned = sum(x != y for x, y in zip(seqs, refined))
        seqs = refined
    state = "DIPLOID" if len(seqs) == 2 and len(gs) == 2 else "UNRESOLVED"
    if len(seqs) == 2 and seqs[0] == seqs[1] and n != 1:
        seqs = seqs[:1]
        state = "IDENTICAL_CORE_UNRESOLVED"
    if diag["decision"] == "HOM":
        if not (parent and len(gs) == 1 and seqs == [single] and single):
            raise ValueError(
                "provider: invalid input, expected parent and len(gs)==1 and seqs==[single] and single"
            )
        seqs = [single, single]
        state = "DIPLOID"
    v4 = {"decision": "preserve"}
    if parent and state != "DIPLOID":
        v4 = {"decision": "unavailable", "lengths": [None, None]}
    if not parent:
        v4 = {"decision": "no_assembly", "haplotypes": 0}
    if not parent and state != "DIPLOID":
        # No arbitrary choice of two child copies among three or more clusters.
        seqs = []
    distinct = sorted(set(seqs))
    gt = [0 if x == reference[1:] else 1 + distinct.index(x) for x in seqs]
    if state != "DIPLOID":
        gt.append(None)
    alleles = []
    for i, x in enumerate(seqs):
        options = [v for v in distinct if len(v) == len(x)]
        alleles.append(
            dict(
                index=i,
                length=len(x),
                sequences=options,
                sequence_mapping_unique=len(options) == 1,
            )
        )
    return dict(
        sample=sample,
        gt=gt,
        al=list(map(len, seqs)),
        alleles=alleles,
        reference=reference,
        provider="native_v41",
        route41="unchanged",
        assembly4=v4,
        genotype36=diag,
        phase_pair=bool(phased),
        state=state,
        clusters=len(gs),
        depths=list(map(len, gs)),
        templates=chosen,
        calibrated=tuned,
        group_R=eligible,
        rescued=rescued,
        strand_adjusted=changes_by_strand,
        realigned=changes,
        poa_changes=sum(x != core[k] for x, k in zip(seqs, chosen)),
    )
