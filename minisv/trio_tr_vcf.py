"""Canonical native candidates. Coordinates are catalog intervals, lengths are parental."""
import gzip
import os
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

from .trio_c3_only import indexed_fasta
from .trio_repeat_alleles import molecule_id
from .trio_vcf import encode_info_value, parse_info

# VCF Integer fields such as END and SUPPORT use signed 32-bit values.
MAX_VCF_INT = 2**31 - 1

INFO = (
    ("SVTYPE", "1", "String", "Parent-relative candidate type"),
    ("SVLEN", "1", "Integer", "Signed child minus parent length in bases"),
    ("END", "1", "Integer", "End of the catalog candidate representation"),
    ("TRID", "1", "String", "Percent encoded zero-based half-open catalog interval"),
    ("RNAMES", ".", "String", "One percent encoded name per molecule"),
    ("SUPPORT", "1", "Integer", "Distinct supporting molecules"),
    ("DELTA_BASIS", "1", "String", "Length baseline"),
    ("ORIGIN_RESOLVED", "1", "Integer", "One only when origin has been resolved"),
    ("MINISV_INFO_ENCODING", "1", "String", "Encoding for TRID and RNAMES"),
    ("TR_ROUTE", "1", "String", "Native discovery route"),
)


def header(ref, child, parents):
    """The producer and reader share one versioned sites-only schema."""
    yield "##fileformat=VCFv4.2"
    yield "##source=MiniSV_native_v52a"
    yield "##minisv_trio=" + ",".join(encode_info_value(s) for s in (*parents, child))
    yield "##reference=" + Path(os.fsdecode(ref.filename)).resolve().as_uri()
    for c in sorted(ref.references):
        yield f"##contig=<ID={c},length={ref.get_reference_length(c)}>"
    for kind in ("INS", "DEL"):
        yield f'##ALT=<ID={kind},Description="Parent-relative {kind} candidate">'
    for name, number, typ, desc in INFO:
        yield f'##INFO=<ID={name},Number={number},Type={typ},Description="{desc}">'
    yield "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"


def record(ref, child, index, event):
    """Reject invalid candidates before encoding. A read name is one molecule token."""
    chrom, a, b = (event[k] for k in ("chrom", "start", "end"))
    delta, depth, names = (event[k] for k in ("ranked_delta", "depth", "names"))
    route = event["route"]
    if (
        event["sample"] != child
        or not re.fullmatch(r"[A-Za-z0-9_.-]+", child)
        or not re.fullmatch(r"(?:chr)?(?:[1-9]|1[0-9]|2[0-2])", chrom)
        or route not in ("adaptive", "supplement")
        or any(
            not isinstance(x, int) or isinstance(x, bool)
            for x in (a, b, delta, depth, index)
        )
        or index < 0
        or not 30 <= abs(delta) <= 50000
        or not 1 <= a < b <= min(MAX_VCF_INT, ref.get_reference_length(chrom))
        or depth > MAX_VCF_INT
        or not isinstance(names, list)
        or any(
            not isinstance(n, str)
            or n in (".", "*")
            or not re.fullmatch(r"[!-?A-~]{1,254}", n)
            for n in names
        )
        or not len({molecule_id(n) for n in names}) == len(names) == depth >= 2
    ):
        raise ValueError(f"{child} {chrom}:{a}-{b} invalid native support or interval")
    base = ref.fetch(chrom, a, a + 1).upper()
    if base not in ("A", "C", "G", "T", "N"):
        raise ValueError(f"{chrom}:{a} missing reference base")
    kind = "INS" if delta > 0 else "DEL"
    code = f"{chrom}_{a}_{b}_native"
    encoded = ",".join(encode_info_value(n) for n in sorted(names))
    return (
        f"{chrom}\t{a+1}\t{child}.Native.{index}\t{base}\t<{kind}>\t.\tPASS\t"
        f"SVTYPE={kind};SVLEN={delta};END={a+1 if delta>0 else b};TRID={code};"
        f"RNAMES={encoded};SUPPORT={depth};DELTA_BASIS=PARENT_ALLELE;"
        f"ORIGIN_RESOLVED=0;MINISV_INFO_ENCODING=percent;TR_ROUTE={route}"
    )


def _parse(line, ref, child):
    chrom, pos, rid, base, alt, qual, status, raw = line.split("\t")
    parts = raw.split(";")
    info = parse_info(raw, f"record {rid}")
    if len(info) != len(parts) or info.keys() != {k[0] for k in INFO}:
        raise ValueError("missing, duplicate or unknown INFO")
    code = info["TRID"]
    match = re.fullmatch(re.escape(chrom) + r"_(\d+)_(\d+)_native", code)
    if not match:
        raise ValueError("invalid TRID")
    a, b = map(int, match.groups())
    index = int(rid.removeprefix(child + ".Native."))
    event = dict(
        sample=child,
        chrom=chrom,
        start=a,
        end=b,
        route=info["TR_ROUTE"],
        names=[unquote(n, errors="strict") for n in info["RNAMES"].split(",")],
        depth=int(info["SUPPORT"]),
        ranked_delta=int(info["SVLEN"]),
    )
    # Validate sample, anchor, sign, END, baseline, count and single-pass encoding together.
    expected = record(ref, child, index, event).split("\t")
    if [chrom, pos, rid, base, alt, qual, status] != expected[:7] or set(parts) != set(
        expected[7].split(";")
    ):
        raise ValueError("native candidate does not round trip")
    return code, index, event


def read_native(path, reference, child, parents):
    events = defaultdict(list)
    seen = set()
    previous = None
    opener = gzip.open if str(path).endswith(".gz") else open
    with indexed_fasta(reference) as ref, opener(path, "rt") as stream:
        for i, expected in enumerate(header(ref, child, parents), 1):
            if next(stream, "").rstrip("\r\n") != expected:
                raise ValueError(
                    f"{path}:{i} incompatible native VCF header or reference"
                )
        for i, line in enumerate(stream, i + 1):
            fields = line.split("\t", 3)
            rid = fields[2] if len(fields) > 2 else "?"
            try:
                code, index, event = _parse(line.rstrip("\r\n"), ref, child)
                current = (event["chrom"], event["start"])
                if index in seen or (previous and current < previous):
                    raise ValueError("duplicate ID or unsorted records")
                seen.add(index)
                previous = current
                events[code].append((index, event))
            except (KeyError, ValueError, IndexError) as error:
                raise ValueError(f"{path}:{i} record {rid}: {error}") from error
    return {k: tuple(t for _, t in sorted(rows)) for k, rows in events.items()}


@dataclass(frozen=True)
class NativeLocus:
    path: str
    reference: str
    members: tuple
    events: tuple

    def __str__(self):
        return self.path

    def family(self, names, chrom, start, end, code):
        from .trio_tr_genotype import genotype

        if (
            code != f"{chrom}_{start}_{end}_native"
            or not self.events
            or names != [(r, s) for r, s, _ in self.members]
            or any(
                (t["chrom"], t["start"], t["end"], t["sample"])
                != (chrom, start, end, names[-1][1])
                for t in self.events
            )
        ):
            raise ValueError(f"Native family or interval mismatch for {code}")
        return {
            r: genotype(
                self.reference, bam, s, chrom, start, end, self.events, parent=r != "C"
            )
            for r, s, bam in self.members
        }


def allele_source(config, child, code):
    if "native_vcf" not in child:
        return config.get("trgt_directory")
    events = child["_native_events"].get(code)
    if not events:
        raise ValueError(f"{child['sample']} missing native TRID {code}")
    members = tuple(
        (r, m["sample"], m["bam"])
        for r, m in (("F", config["father"]), ("M", config["mother"]), ("C", child))
    )
    return NativeLocus(child["native_vcf"], config["reference"], members, events)
