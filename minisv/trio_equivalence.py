"""Additional C3 proof for reference deletions with exact movable breakpoints.

The legacy window is never expanded to accept a nearby indel. Recover only
homology-expanded query offsets from a single explicit GSV, anchored by the
original read, parental assembly and reference, on both molecule orientations.
"""
import gzip
from collections import Counter, defaultdict
from functools import lru_cache

import edlib
import pysam

from .trio_c3_only import _target_match, indexed_fasta
from .trio_insertion import project_target, single_placement, valid_projection
from .trio_parent_placement import FLANK, JUNCTION_FLANK, _sequence, unique_spanning
from .trio_repeat_alleles import molecule_id, shifts

PAD = FLANK
BASES = set("ACGT")


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def deleted_template(seq, length, hom):
    """Both coordinate representations must yield identical sequence."""
    if (
        not hom
        or length <= len(hom)
        or len(seq) != 2 * PAD + length + len(hom)
        or set(seq) - BASES
        or seq[PAD : PAD + len(hom)] != hom
    ):
        return None
    left = seq[:PAD] + seq[PAD + length :]
    shift = PAD + len(hom)
    right = seq[:shift] + seq[shift + length :]
    if left != right:
        return None
    # Refuse locally ambiguous outer anchors, including overlapping copies.
    if seq.find(seq[:PAD], 1) >= 0 or seq.find(seq[-PAD:]) != len(seq) - PAD:
        return None
    return left


def close_enough(observed, expected):
    return (
        bool(observed)
        and not set(observed) - BASES
        and edlib.align(observed, expected, mode="NW", k=int(0.08 * len(expected)))[
            "editDistance"
        ]
        >= 0
    )


def verify_molecule(left, repeat, right, template, ref, parent):
    if repeat != template[PAD:-PAD]:
        return False
    if not (
        close_enough(left, template[:PAD]) and close_enough(right, template[-PAD:])
    ):
        return False
    seq = left + repeat + right
    loss = edlib.align(seq, template, mode="NW")["editDistance"]
    if loss > 0.08 * len(template):
        return False
    # The alternative must explain this molecule better than either intact allele.
    return all(
        edlib.align(seq, x, mode="NW", k=loss + 9)["editDistance"] == -1
        for x in (ref, parent)
    )


def gsv_spans(path):
    """Load only contiguous indels with explicit ds repeat annotation."""
    records = defaultdict(list)
    with gzip.open(path, "rt") as f:
        for line in f:
            v = line.rstrip().split("\t")
            if len(v) != 7 or v[5] not in ("+", "-"):
                continue
            pairs = [x.split("=", 1) for x in v[6].split(";") if "=" in x]
            d = dict(pairs)
            if len(d) != len(pairs):
                continue
            if d.get("SVTYPE") != "DEL" or d.get("tsd_seq", ".") == ".":
                continue
            try:
                hom = d["tsd_seq"].upper()
                lo, hi = int(d["qoff_l"]), int(d["qoff_r"])
                a, b = int(v[1]), int(v[2])
                if (
                    hi - lo == len(hom) == int(d["tsd_len"])
                    and min(lo, a) >= 0
                    and b - a == -int(d["SVLEN"])
                    and b - a > len(hom) > 0
                    and not set(hom) - BASES
                ):
                    records[v[3]].append((v[0], a, b, lo, hi, hom, v[5]))
            except (ValueError, KeyError):
                continue
    return records


def _ordinary_deletion(fields, info):
    return (
        info.get("SVTYPE") == "DEL"
        and not info.get("TRID")
        and all(
            info.get(k, "REFERENCE") == "REFERENCE"
            for k in ("DELTA_BASIS", "SVLEN_SOURCE")
        )
        and fields[0].removeprefix("chr") in {str(i) for i in range(1, 23)}
    )


class Equivalence:
    def __init__(self, config, gsv):
        self.spec = config.get("parent_haplotype_alignments") or {}
        self.prefix = {}
        for role, tag in (("father", "F"), ("mother", "M")):
            for j in (0, 1):
                prefix = config[role]["sample"] + ".hap" + str(j + 1) + "."
                self.prefix[prefix] = tag + str(j)
        self.reference = config["reference"]
        self.events = gsv_spans(gsv)
        self.cache = lru_cache(maxsize=256)(self.templates)

    @staticmethod
    def placement(spec, chrom, length, name, rev, x, y, lo, hi, contig_length):
        """The same primary alignment must project both cuts and both anchors."""
        f = single_placement(spec, chrom, x, y)
        if (
            not f
            or f[0] != name
            or not valid_projection(f, length)
            or int(f[1]) != contig_length
            or (f[4] == "-") != rev
        ):
            return False
        points = (lo, lo + PAD, hi - PAD, hi)
        expected = (
            [int(f[3]) - p for p in reversed(points)]
            if rev
            else [p - int(f[2]) for p in points]
        )
        return [project_target(f, p) for p in (x, x + PAD, y - PAD, y)] == expected

    def templates(self, chrom, start, size, ctg, a, b, hom, rev):
        prefixes = [(p, k) for p, k in self.prefix.items() if ctg.startswith(p)]
        if len(prefixes) != 1 or set(self.spec) != {"F0", "F1", "M0", "M1"}:
            return None
        prefix, tag = prefixes[0]
        name = ctg[len(prefix) :]
        # In a reverse placement, the leftmost cut in assembly orientation
        # becomes the rightmost cut in reference orientation.
        h = len(hom)
        if start < h:
            return None
        with indexed_fasta(self.reference) as fa:
            if chrom not in fa.references:
                return None
            length = fa.get_reference_length(chrom)
            left = fa.fetch(chrom, start - h, start).upper()
            right = fa.fetch(chrom, start + size - h, start + size).upper()
        # Every one-base rotation must preserve the deleted allele exactly.
        if len(left) != h or len(right) != h:
            return None
        for c, d in zip(reversed(left), reversed(right)):
            if c != d or c not in BASES:
                break
            start -= 1
        x, y = start - PAD, start + size + h + PAD
        lo, hi = a - PAD, b + h + PAD
        if min(x, lo) < 0 or y > length:
            return None
        with indexed_fasta(self.reference) as fa:
            ref = fa.fetch(chrom, x, y).upper()
        spec = self.spec[tag]
        with indexed_fasta(spec["fasta"]) as fa:
            if name not in fa.references or not self.placement(
                spec,
                chrom,
                length,
                name,
                rev,
                x,
                y,
                lo,
                hi,
                fa.get_reference_length(name),
            ):
                return None
            parent = fa.fetch(name, lo, hi).upper()
        if rev:
            parent, hom = rc(parent), rc(hom)
        alt = deleted_template(ref, size, hom)
        if not alt or deleted_template(parent, b - a, hom) != alt:
            return None
        return ref, parent, alt, start

    def needs_check(
        self, fields, info, supported, intervals, count, flank, max_diff, ratio
    ):
        """Recheck legacy hits with repeated evidence longer than the window pad."""
        if not _ordinary_deletion(fields, info):
            return False
        size = -int(info["SVLEN"])
        if size < 30:
            return False
        mol = set()
        for name in supported:
            left, right = intervals[name][0]
            for _, a, b, lo, hi, hom, _ in self.events.get(name, []):
                if (
                    len(hom) > flank
                    and left <= lo <= hi <= right
                    and (
                        abs(size - (b - a)) <= max_diff
                        or min(size, b - a) >= ratio * max(size, b - a)
                    )
                ):
                    mol.add(molecule_id(name))
                    break
        # A minority of long-homology hits can still be decisive at the cutoff.
        return len(mol) >= max(3, count) or len(supported) - len(mol) < count

    def prove(self, fields, info, reads, count, flank, max_diff=50, ratio=0.6):
        from .trio_locus import query_interval

        reasons = Counter()
        if not _ordinary_deletion(fields, info):
            return set(), "out_of_scope"
        chrom, s, size = fields[0], int(fields[1]), -int(info["SVLEN"])
        if size < 30 or int(info.get("END", s + size)) != s + size:
            return set(), "noncanonical_span"
        ref, alt = fields[3].upper(), fields[4].upper()
        if len(ref) not in (1, size + 1) or (
            alt != "<DEL>" and (len(ref) != size + 1 or alt != ref[:1])
        ):
            return set(), "unresolved_alleles"
        with indexed_fasta(self.reference) as fa:
            if chrom not in fa.references or s + size > fa.get_reference_length(chrom):
                return set(), "reference_mismatch"
            if ref != "N" and fa.fetch(chrom, s - 1, s - 1 + len(ref)).upper() != ref:
                return set(), "reference_mismatch"
            length = fa.get_reference_length(chrom)
        valid = {}
        for r in reads:
            if (
                not 20 <= r.mapping_quality < 255
                or not r.query_sequence
                or r.reference_name != chrom
                or r.header.get_reference_length(chrom) != length
            ):
                continue
            name = r.query_name
            old = query_interval(r, s - 1, s + size, flank)
            matches = []
            for ctg, a, b, lo, hi, hom, strand in self.events.get(name, []):
                gap = abs(size - (b - a))
                if gap > min(50, 0.08 * size) or (
                    gap > max_diff and min(size, b - a) < ratio * max(size, b - a)
                ):
                    continue
                if not old or not (old[0] <= lo <= old[1] or old[0] <= hi <= old[1]):
                    continue
                rev = r.is_reverse != (strand == "-")
                pack = self.cache(chrom, s, size, ctg, a, b, hom, rev)
                if not pack:
                    reasons["template_mismatch"] += 1
                    continue
                ref, parent, alt, canon = pack
                span = query_interval(r, canon, canon + size + len(hom), PAD)
                if not span or not span[0] < lo < hi < span[1]:
                    reasons["no_full_span"] += 1
                    continue
                seq = r.get_forward_sequence().upper()
                left, core, right = seq[span[0] : lo], seq[lo:hi], seq[hi : span[1]]
                if r.is_reverse:
                    left, core, right = rc(right), rc(core), rc(left)
                if not verify_molecule(left, core, right, alt, ref, parent):
                    reasons["sequence_mismatch"] += 1
                    continue
                matches.append((lo, hi))
            if len(matches) == 1:
                valid[name] = r.is_reverse
        molecules = Counter(molecule_id(k) for k in valid)
        unique = {k for k in valid if molecules[molecule_id(k)] == 1}
        strands = Counter(valid[k] for k in unique)
        summary = "forward={},reverse={},rejected={}".format(
            strands[False], strands[True], dict(reasons)
        )
        if len(unique) < max(3, count) or len(strands) != 2:
            return set(), summary
        return unique, summary


def check_equivalent_parents(event, reference, bams, rate):
    """Veto only. Equivalent deletions must not escape a short parental junction."""
    ref, alt = event["reference_allele"], event["child_sequence"]
    offsets = shifts(alt, ref)
    if len(offsets) == 1:
        return
    chrom, start, end = event["chrom"], event["start"], event["end"]
    flags = event["audit_flags"]
    first, last = offsets.start - PAD, offsets.stop - 1 - PAD
    left, right = start + first - PAD, end + last + PAD
    # Do not certify a negative if the equivalent range reaches a template edge.
    with indexed_fasta(reference) as fa:
        if (
            first <= -PAD
            or last >= PAD
            or left < 0
            or right > fa.get_reference_length(chrom)
        ):
            flags.append("EQUIVALENT_JUNCTION_RANGE_UNRESOLVED")
            return
        context = fa.fetch(chrom, left, right).upper()
    if len(context) != right - left or set(context) - BASES:
        flags.append("EQUIVALENT_JUNCTION_RANGE_UNRESOLVED")
        return
    size = end - start
    for role in "FM":
        audit = event["parent_placement_check"][role]
        matches = {}
        issues = {}
        with pysam.AlignmentFile(bams[role], "rb", require_index=True) as src:
            records = list(src.fetch(chrom, left, right))
        for h in (PAD, JUNCTION_FLANK):
            # Even with all deletions in this alignment inside the window,
            # an overlong projection cannot fit the ALT edit budget. Keep
            # every alignment of any potentially relevant name to detect ties.
            names = {
                r.query_name
                for r in records
                if not r.query_length
                or (2 * h + size - sum(n for op, n in r.cigartuples or () if op == 2))
                * (1 - rate)
                <= 2 * h
            }
            candidates = [r for r in records if r.query_name in names]
            if not candidates:
                continue
            for shift in range(first, last + 1):
                if not shift:
                    continue
                pos = start + shift
                lo, hi = pos - h, pos + size + h
                intact = context[lo - left : hi - left]
                deleted = intact[:h] + intact[-h:]
                reads = unique_spanning(candidates, lo, hi, unresolved=issues)
                for name, r in reads.items():
                    if name in matches:
                        continue
                    seq = _sequence(r, lo, hi)
                    if not seq:
                        issues[name] = "unreadable_sequence"
                    elif _target_match(seq, intact, deleted, rate):
                        matches[name] = dict(name=name, start=pos, flank=h)
        if issues:
            audit["unresolved_names"] = sorted(
                set(audit["unresolved_names"]) | issues.keys()
            )
            audit["status"] = "INCONCLUSIVE"
            flags.append("PLACEMENT_CHECK_INCONCLUSIVE")
        if matches:
            audit["equivalent_matches"] = [matches[n] for n in sorted(matches)]
            audit["status"] = "MATCH"
            flags.append("EQUIVALENT_PARENT_SUPPORT")
