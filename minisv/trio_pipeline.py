"""One-entry workflow from prepared family inputs to reviewed DNM candidates."""

import concurrent.futures
import gzip
import hashlib
import json
import shutil
import subprocess
import time
from collections import Counter
from functools import partial
from pathlib import Path

import pysam

from .trio_c3_only import group_calls, indexed_fasta, review_deletion
from .trio_finalize import catalog_interval, classify
from .trio_finalize import run as finalize
from .trio_io import combine_parents, compressed_writer, extract_candidate_reads
from .trio_local import compare_locus, file_component, full_read_evidence
from .trio_locus import candidate_region, filter_locus
from .trio_origin_review import ROUTE
from .trio_prepare import prepare_candidates
from .trio_repeat_review import review_f05
from .trio_review import assign_tiers, review
from .trio_tr_vcf import allele_source, read_native
from .trio_types import partition_for_review
from .trio_vcf import (
    decode_info_value,
    parse_info,
    read_names,
    staged_outputs,
    validate_output_paths,
)


def state(out, stage, **values):
    payload = dict(stage=stage, time=time.strftime("%Y-%m-%dT%H:%M:%S%z"), **values)
    temp = out / "status.tmp"
    temp.write_text(json.dumps(payload, indent=2))
    temp.replace(out / "status.json")


def read_records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as source:
        for line in source:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF row in {path}")
            if fields[6] not in ("PASS", "."):
                continue
            info = parse_info(fields[7], f"{path}: record {fields[2]}")
            yield fields, info


def family_bams(config, child):
    return dict(C=child["bam"], F=config["father"]["bam"], M=config["mother"]["bam"])


def generate_local(job):
    directory, child, father, mother, trid, chrom, start, end, bams, output = job
    data = compare_locus(
        directory, child, chrom, start, end, trid, father=father, mother=mother
    )
    data["full_reads"] = {
        role: full_read_evidence(path, chrom, start, end, data["models"])
        for role, path in bams.items()
    }
    data["source_bams"] = bams
    data["source_directory"] = str(directory)
    Path(output).write_text(json.dumps(data))
    return output


def review_job(job):
    path, events, reference, bams, rate, directory = job
    data = json.loads(Path(path).read_text())
    chrom, start, end = catalog_interval(data)
    # Cached read counts must not hide current parental support.
    data["full_reads"] = {
        role: full_read_evidence(
            bam,
            chrom,
            start,
            end,
            data["models"],
            sample=data["family"][role]["sample"],
        )
        for role, bam in bams.items()
    }
    source = directory or data.get("source_directory")
    if source:
        family = data["family"]
        fresh = compare_locus(
            source,
            data["child"],
            chrom,
            start,
            end,
            data["trid"],
            family["F"]["sample"],
            family["M"]["sample"],
        )
        if (
            fresh["models"] != data["models"]
            or fresh["transmissions"] != data["transmissions"]
            or any(fresh["family"][r]["gt"] != family[r]["gt"] for r in "CFM")
        ):
            raise ValueError(
                f"Cached TRGT models changed: {path}; use --recompute-local"
            )
    for event in events:
        event["evidence"][str(rate)] = classify(
            data,
            event["child_model"],
            event["delta"],
            rate,
            minimum=event["minimum_variant_length"],
        )
    return review(
        data,
        events,
        reference,
        bams,
        rate,
        trgt_directory=directory,
    )


def _combine_insertion_reviews(rows):
    """Combine provenance only after each C3 representation has been reviewed."""
    if len(rows) == 1:
        return rows[0]
    sources = ("c3_event_ids", "c3_record_ids")
    ids = {key: sorted({v for row in rows for v in row[key]}) for key in sources}
    evidence = [{k: v for k, v in row.items() if k not in sources} for row in rows]
    if all(item == evidence[0] for item in evidence[1:]):
        return dict(evidence[0], **ids)

    # Never resolve disagreement by choosing the first caller or pooling reads.
    # Keep the full per-source decisions, including any veto or failed rescue.
    priority = {
        "INSUFFICIENT_OR_CONFLICTING_EVIDENCE": 0,
        "REVIEW_REQUIRED": 1,
        "HIGH_CONFIDENCE_CANDIDATE": 2,
    }
    ordered = sorted(rows, key=lambda r: (priority[r["tier"]], r["c3_event_ids"]))
    result = dict(ordered[0], **ids, representation_reviews=ordered)
    flags = {f for row in rows for f in row["audit_flags"]}
    result["audit_flags"] = sorted(flags | {"C3_REPRESENTATION_CONFLICT"})
    if result["tier"] == "HIGH_CONFIDENCE_CANDIDATE":
        result["tier"] = "REVIEW_REQUIRED"
    result.pop("evidence_route", None)
    if result.get("repeat_review", {}).get("status") == "RESCUED":
        result["repeat_review"] = dict(status="HELD", reason="representation_conflict")
    return result


def _unique_insertions(calls, reviews):
    """Compare actual alleles, not proximity, support names or a truncated hash."""
    groups = {}
    for call, row in zip(calls, reviews, strict=True):
        ref, alt = call["ref"].upper(), call["alt"].upper()
        key = (call["sample"], call["chrom"], call["pos0"], ref, alt)
        if (
            not alt.startswith(ref)
            or len(alt) <= len(ref)
            or set(ref + alt) - set("ACGT")
        ):
            # Symbolic/complex ALT text cannot prove sequence identity. F04's
            # legacy ID only hashes ALT, so distinct unresolved calls can tie.
            key += (call.get("event_id"), call["length"])
        groups.setdefault(key, []).append(row)
    counts = Counter(rows[0]["event_id"] for rows in groups.values())
    for key, rows in groups.items():
        event = _combine_insertion_reviews(rows)
        if counts[event["event_id"]] > 1 and (
            "INSERTION_REPRESENTATION_UNRESOLVED" in event["audit_flags"]
        ):
            suffix = hashlib.sha256(json.dumps(key).encode()).hexdigest()[:16]
            event = dict(event, event_id=f"{event['event_id']}.unresolved.{suffix}")
        yield event


def review_c3_only(c3, config, children, rate, workers, out, local=()):
    groups = group_calls(c3, minimum=config.get("minimum_variant_length", 50))
    family_id = config["father"]["sample"] + "__" + config["mother"]["sample"]
    jobs = [
        (
            calls,
            config["reference"],
            family_bams(config, children[sample]),
            rate,
            family_id,
        )
        for (sample, _chrom, _pos, _length), calls in groups.items()
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        deletion_reviewer = partial(
            review_deletion, equivalent_junctions=config.get("c3_equivalence") is True
        )
        reviewed = list(pool.map(deletion_reviewer, jobs))
        if any(r["type"] == "INS" for r in c3):
            insertions = [
                r
                for r in c3
                if r["type"] == "INS"
                and r["basis"] == "REFERENCE"
                and r["length"] >= max(30, config.get("minimum_variant_length", 50))
                and r.get("ref")
                and r.get("alt")
            ]
            ins_jobs = [
                (
                    r,
                    config["reference"],
                    family_bams(config, children[r["sample"]]),
                    config.get("parent_haplotype_alignments") or {},
                    rate,
                    family_id,
                )
                for r in insertions
            ]
            linked = [
                [e for e in local if e["chrom"] == call["chrom"]] for call in insertions
            ]
            if config.get("multipath_catalog"):
                from .trio_multipath import family_insertions, review_mp

                reviewer = partial(
                    review_mp,
                    catalog_path=config["multipath_catalog"],
                    root=str(out / "phased_paths"),
                    sites=family_insertions(insertions) if len(children) > 1 else None,
                )
            else:
                reviewer = review_f05
            reviews = pool.map(reviewer, ins_jobs, linked)
            unique = list(_unique_insertions(insertions, reviews))
            if config.get("supplemental_review"):
                from .trio_supplement import supplement_insertions

                unique = supplement_insertions(unique, ins_jobs, pool)
            reviewed.extend(unique)
    _write_rows(out / "c3_only_reviewed.jsonl", reviewed)
    return reviewed


def run_c3(child, config, out, threads):
    """Reuse explicit evidence or align complete candidate molecules to parents."""
    cached = child.get("c3_vcf")
    source = cached or child["candidate_vcf"]
    pending = out / "structural_pending.jsonl"
    normalized = out / "c3_supported_input.vcf"
    extra = out / "candidate_supported_input.vcf"
    sources = [source]
    if cached:
        sources.extend(child.get("candidate_vcfs", []))
        if child.get("candidate_vcf"):
            sources.append(child["candidate_vcf"])
    sources = list(dict.fromkeys(sources))
    outputs = [normalized, pending, extra]
    validate_output_paths(sources, outputs)
    if any(path.exists() or path.is_symlink() for path in outputs):
        raise FileExistsError(f"C3 outputs already exist in {out}")
    if not cached and any(path != Path(source) for path in out.iterdir()):
        raise FileExistsError(f"C3 requires an empty work directory: {out}")
    count = partition_for_review(source, normalized, pending, append=False)
    for path in sources[1:]:
        partition_for_review(path, extra, pending)
    if cached or not count:
        return str(normalized)
    return _align_c3(child, config, out, threads, str(normalized))


def _align_c3(child, config, out, threads, vcf):
    from .cli import EvalOpt, opt
    from .filtercaller import othercaller_filterasm
    from .read_parser import load_reads

    minimum = config.get("minimum_variant_length", 50)
    paf, gsv = child.get("parent_paf"), child.get("parent_gsv")
    if not paf:
        haps = config.get("parent_assemblies", [])
        if len(haps) != 4:
            raise ValueError(
                "Four parental haplotype FASTAs or existing C3/PAF evidence required"
            )
        fq = out / "child_reads.fq.gz"
        extracted = extract_candidate_reads(vcf, child["bam"], fq, threads)
        parents = out / "parents.fa"
        combine_parents(
            haps, config["father"]["sample"], config["mother"]["sample"], parents
        )
        paf = str(out / "parents.paf.gz")
        command = [
            config.get("minimap2", "minimap2"),
            "--ds",
            "-t",
            str(threads),
            "-cx",
            "map-hifi",
            "-s50",
            "-I100g",
            "--secondary=no",
            str(parents),
            str(fq),
        ]
        (out / "alignment_command.json").write_text(json.dumps(command, indent=2))
        with (out / "minimap2.log").open("w") as log, compressed_writer(
            paf, "wb", min(16, threads)
        ) as target:
            with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=log) as proc:
                shutil.copyfileobj(proc.stdout, target)
                if proc.wait():
                    raise RuntimeError("minimap2 failed; see minimap2.log")
        with gzip.open(paf, "rt") as source:
            if extracted["requested"] and not any(line.strip() for line in source):
                raise RuntimeError(
                    "No parental alignments for requested candidate molecules"
                )
    if not gsv:
        gsv = str(out / "parents.gsv.gz")
        options = opt(
            cen={},
            min_mapq=0,
            min_mapq_end=0,
            min_len=minimum,
            min_frac=0.7,
            max_cnt_10k=5,
        )
        with compressed_writer(gsv, "wt", min(16, threads)) as target:
            load_reads(paf, options, target)
    legacy = out / "legacy_C3.vcf"
    options = EvalOpt(
        min_len=minimum,
        min_count=3,
        read_len_ratio=0.6,
        min_len_ratio=0.6,
        print_all=True,
    )
    options.max_diff_len = 50
    with legacy.open("w") as target:
        othercaller_filterasm(
            vcf, options, vcf, gsv, str(out / "legacy_C3.stat"), "", target
        )
    selected = out / "locus_C3.vcf"
    filter_locus(
        str(legacy),
        child["bam"],
        gsv,
        str(selected),
        str(out / "locus_C3.audit.tsv"),
        min_count=3,
        paf=paf,
        equivalence=config if config.get("c3_equivalence") is True else None,
    )
    return str(selected)


def _reaches_locus(row, intervals, fa):
    """An insertion slides one base while the next reference base matches
    the rotating insertion. Only the nearest boundary on each side matters.
    Cuts include both ends of a half-open interval of bases.
    """
    ref, alt = row["ref"].upper(), row["alt"].upper()
    cut = row["pos0"] + len(ref)
    ins = alt[len(ref) :]
    if not ref or not alt.startswith(ref) or not ins or set(alt) - set("ACGT"):
        return False
    left = right = None
    for start, end in intervals:
        if start <= cut <= end:
            return True
        if end < cut and (left is None or end > left):
            left = end
        if start > cut and (right is None or start < right):
            right = start
    chrom = row["chrom"]
    if chrom not in fa.references or cut > fa.get_reference_length(chrom):
        return False
    for stop, step in ((left, -1), (right, 1)):
        if stop is None:
            continue
        pos = cut
        while pos != stop:
            n = min(4096, abs(stop - pos))
            lo = pos if step == 1 else pos - n
            bases = fa.fetch(chrom, lo, lo + n).upper()
            shift = (lo - cut) % len(ins)
            expected = (ins * (1 + (shift + n) // len(ins)))[shift : shift + n]
            if bases != expected:
                break
            pos += step * n
        if pos == stop:
            return True
    return False


def c3_events(sample, vcf, local_paths, *, retry_reference=None):
    """Exact representation dedup; local sequence events receive final dedup."""
    catalog = []
    for path in local_paths:
        data = json.loads(Path(path).read_text())
        catalog.append((*catalog_interval(data), data["trid"]))
    groups = {}
    for a, info in read_records(vcf):
        if info.get("SVTYPE") not in ("INS", "DEL"):
            raise ValueError("Use partition_for_review before c3_events")
        if (
            int(a[1]) < 1
            or not info.get("SVTYPE")
            or "," in a[4]
            or not int(info.get("SVLEN", 0))
        ):
            raise ValueError(f"Invalid biallelic C3 record: {a[2]}")
        names = sorted(read_names(info))
        basis = info.get("DELTA_BASIS", info.get("SVLEN_SOURCE", "REFERENCE"))
        key = (a[0], a[1], a[3], a[4], info["SVTYPE"], info["SVLEN"], basis)
        if basis != "REFERENCE":
            key += (tuple(names),)
        groups.setdefault(key, []).append(dict(id=a[2], names=names, info=info))
    rows = []
    for n, (key, records) in enumerate(groups.items(), 1):
        chrom, pos, ref, alt, typ, length, basis = key[:7]
        trids = {
            decode_info_value(r["info"], "TRID")
            for r in records
            if r["info"].get("TRID")
        }
        trids.update(
            trid for c, s, e, trid in catalog if c == chrom and s <= int(pos) - 1 < e
        )
        rows.append(
            dict(
                event_id=f"{sample}.C3.{n}",
                sample=sample,
                chrom=chrom,
                pos0=int(pos) - 1,
                type=typ,
                length=abs(int(length)),
                basis=basis,
                ref=ref,
                alt=alt,
                record_ids=[r["id"] for r in records],
                records=records,
                overlapping_local_loci=sorted(trids),
                status="C3_ONLY_NOT_FINAL_CONFIDENCE",
            )
        )
    # Preserve existing evidence links. An equivalent cut vetoes only a retry.
    if retry_reference and catalog:
        intervals = {}
        for chrom, start, end, _ in catalog:
            intervals.setdefault(chrom, []).append((start, end))
        with indexed_fasta(retry_reference) as fa:
            for row in rows:
                if (
                    row["type"] == "INS"
                    and row["basis"] == "REFERENCE"
                    and row["length"] >= 50
                    and not row["overlapping_local_loci"]
                    and _reaches_locus(row, intervals.get(row["chrom"], ()), fa)
                ):
                    row["retry_local_overlap"] = True
    return rows


def _file(path):
    if not Path(path).is_file():
        raise ValueError(f"Missing input file: {path}")


def _candidates(child):
    return any(
        child.get(k)
        for k in ("candidate_vcf", "candidate_vcfs", "trgt_signal", "native_vcf")
    )


def _native_inputs(config, child):
    if "native_v41_directory" in child or "_native_events" in child:
        raise ValueError("Use native_vcf for native TR input")
    if "native_vcf" not in child:
        return child
    path = child["native_vcf"]
    if not isinstance(path, str) or not path or not Path(path).is_file():
        raise ValueError(f"Missing native_vcf for {child['sample']}")
    if config.get("trgt_directory") or any(
        k in child for k in ("candidate_vcf", "trgt_signal", "local_directory")
    ):
        raise ValueError(
            "native_vcf replaces candidate_vcf, TRGT and cached local models"
        )
    for other in child.get("candidate_vcfs", []):
        if Path(path).samefile(other) or any(
            info.get("TRID") for _, info in read_records(other)
        ):
            raise ValueError("native_vcf requires separate non-TR candidate_vcfs")
    from .trio_tr_consensus import consensus_engine

    parents = (config["father"]["sample"], config["mother"]["sample"])
    events = read_native(path, config["reference"], child["sample"], parents)
    consensus_engine()
    return dict(child, candidate_vcf=path, _native_events=events)


def validate(config, recompute_local=False, *, structural_only=False):
    """Validate the same inputs for check and run, before starting any alignment."""
    if not isinstance(config.get("supplemental_review", False), bool):
        raise ValueError("supplemental_review must be a boolean")
    if config.get("supplemental_review") and not structural_only:
        if config.get("minimum_variant_length") != 30 or not all(
            child.get("native_vcf") for child in config["children"]
        ):
            raise ValueError(
                "supplemental_review requires native VCFs and a 30 bp minimum"
            )
    if not isinstance(config.get("c3_equivalence", False), bool):
        raise ValueError("c3_equivalence must be a boolean")
    minimum = config.get("minimum_variant_length", 50)
    if isinstance(minimum, bool) or not isinstance(minimum, int) or minimum < 30:
        raise ValueError("minimum_variant_length must be an integer >= 30")
    if config.get("structural_confidence_policy", "audit") not in (
        "audit",
        "strict_v1",
    ):
        raise ValueError("Unknown structural_confidence_policy")
    for key in ("confidence_policy", "parent_readability_policy"):
        if config.get(key, "strict") != "strict":
            raise ValueError(f"Only strict {key} is supported")
    if config.get("analysis_scope", "regular") != "regular":
        raise ValueError("Only regular analysis_scope is supported")
    members = [config["father"], config["mother"], *config["children"]]
    ids = [file_component(m["sample"]) for m in members]
    if (
        len(ids) != len(set(ids))
        or not config["children"]
        or any(len(s.split()) != 1 for s in ids)
    ):
        raise ValueError(
            "Expected distinct family identifiers without whitespace and at least one child"
        )
    with indexed_fasta(config["reference"]) as ref:
        lengths = dict(zip(ref.references, ref.lengths))
    seen = set()
    for member in members:
        sample = member["sample"]
        stat = Path(member["bam"]).stat()
        key = stat.st_dev, stat.st_ino
        if key in seen:
            raise ValueError("Distinct BAM files required for all family members")
        seen.add(key)
        with pysam.AlignmentFile(member["bam"], require_index=True) as bam:
            names = {r["SM"] for r in bam.header.to_dict().get("RG", []) if r.get("SM")}
            if names and names != {sample}:
                raise ValueError(f"BAM sample mismatch: {sample}")
            if any(lengths.get(c) != n for c, n in zip(bam.references, bam.lengths)):
                raise ValueError(f"BAM/reference contig mismatch: {sample}")
    if structural_only:
        for child in config["children"]:
            if not isinstance(child.get("candidate_vcfs", []), list):
                raise ValueError("candidate_vcfs must be a list")
        return
    paths = config.get("parent_haplotype_alignments")
    if "multipath_catalog" in config:
        from .trio_anchors import load_catalog
        from .trio_repeat_alleles import Hold

        catalog = config["multipath_catalog"]
        if not isinstance(catalog, str) or not catalog or not Path(catalog).is_file():
            raise ValueError("multipath_catalog requires a readable file path")
        try:
            load_catalog(catalog, config["reference"])
        except Hold as exc:
            raise ValueError(f"multipath_catalog {catalog}: {exc}") from exc
        if not paths:
            raise ValueError("multipath_catalog requires parental haplotype alignments")
    if paths:
        if set(paths) != {"F0", "F1", "M0", "M1"}:
            raise ValueError("Expected F0, F1, M0, M1 parental paths")
        for spec in paths.values():
            _file(spec["paf"])
            with indexed_fasta(spec["fasta"]):
                pass
    for child in config["children"]:
        if not isinstance(child.get("candidate_vcfs", []), list):
            raise ValueError("candidate_vcfs must be a list")
        child = _native_inputs(config, child)
        cached = child.get("local_directory") and not recompute_local
        if recompute_local and not (
            _candidates(child)
            and (config.get("trgt_directory") or child.get("native_vcf"))
        ):
            raise ValueError(
                "Recomputing local evidence requires candidates and trgt_directory"
            )
        if cached and not any(Path(child["local_directory"]).glob("*.json")):
            raise ValueError(f"No cached evidence for {child['sample']}")
        if not cached and not _candidates(child) and not child.get("c3_vcf"):
            raise ValueError("Supply candidate inputs or a C3 VCF")
        if child.get("trgt_signal") and not config.get("trgt_directory"):
            raise ValueError("trgt_signal requires trgt_directory")
        if child.get("trgt_signal") and not (cached and child.get("c3_vcf")):
            directory = Path(config["trgt_directory"])
            for member in (config["father"], config["mother"], child):
                name = member["sample"]
                with pysam.AlignmentFile(
                    str(directory / f"{name}.spanning.sorted.bam"), require_index=True
                ):
                    pass
                with pysam.VariantFile(str(directory / f"{name}.sorted.vcf.gz")) as vcf:
                    if name not in vcf.header.samples or vcf.index is None:
                        raise ValueError(f"Missing TRGT sample or index: {name}")
        for key in (
            "candidate_vcf",
            "trgt_signal",
            "parent_paf",
            "parent_gsv",
            "c3_vcf",
        ):
            if child.get(key):
                _file(child[key])
        for path in child.get("candidate_vcfs", []):
            _file(path)
        if child.get("c3_vcf"):
            continue
        if not _candidates(child):
            raise ValueError("C3 VCF or candidate VCF is required")
        if config.get("c3_equivalence") and not paths:
            raise ValueError("c3_equivalence requires parental haplotype alignments")
        if not child.get("parent_paf"):
            if child.get("parent_gsv"):
                raise ValueError("parent_gsv requires its matching parent_paf")
            haps = config.get("parent_assemblies", [])
            if not haps and not child.get("trgt_signal"):
                # Junction-only VCFs do not require child-to-parent alignment.
                from .trio_types import normalize_record

                sources = list(child.get("candidate_vcfs", []))
                if child.get("candidate_vcf"):
                    sources.append(child["candidate_vcf"])
                if not any(
                    normalize_record(row)[1]["SVTYPE"] in ("INS", "DEL")
                    for source in sources
                    for row, _ in read_records(source)
                ):
                    continue
            if len(haps) != 4:
                raise ValueError("Four parental haplotype FASTAs required")
            for path in haps:
                _file(path)
            if config.get("c3_equivalence") and any(
                not Path(path).samefile(paths[key]["fasta"])
                for path, key in zip(haps, ("F0", "F1", "M0", "M1"), strict=True)
            ):
                raise ValueError(
                    "c3_equivalence requires the same ordered parental FASTAs"
                )
            if not shutil.which(config.get("minimap2", "minimap2")):
                raise ValueError("minimap2 executable not found")


def _prepare_family(config, out, workers, recompute):
    """Keep explicit caches distinct from freshly found zero-locus samples."""
    jobs, c3, samples, empty = [], [], [], []
    caches = {}
    children = {}
    for entry in config["children"]:
        child = _native_inputs(config, dict(entry))
        sample = child["sample"]
        children[sample] = child
        folder = out / "children" / sample
        folder.mkdir(parents=True)
        cached = child.get("local_directory") and not recompute
        if _candidates(child) and not (cached and child.get("c3_vcf")):
            # With precomputed C3 the other callers still supply structural
            # records. Never re-interpret their raw records as native loci.
            precomputed = child.get("native_vcf") and child.get("c3_vcf")
            inputs = dict(child, candidate_vcfs=[]) if precomputed else child
            child["candidate_vcf"] = prepare_candidates(inputs, config, folder)
            if not precomputed:
                child.pop("candidate_vcfs", None)
        bams = family_bams(config, child)
        if cached:
            local = Path(child["local_directory"])
            for path in sorted(local.glob("*.json")):
                data = json.loads(path.read_text())
                if any(
                    s.get("provider") == "native_v41"
                    for s in data.get("family", {}).values()
                ):
                    raise ValueError(
                        "Native evidence requires native_vcf and fresh family reads"
                    )
                trid = file_component(data["trid"])
                if (sample, trid) in caches or data["child"] != sample:
                    raise ValueError(f"Cached locus mismatch: {path}")
                expected = dict(
                    C=sample, F=config["father"]["sample"], M=config["mother"]["sample"]
                )
                if any(
                    data["family"][r]["sample"] != name for r, name in expected.items()
                ):
                    raise ValueError(f"Cached family mismatch: {path}")
                sources = data.get("source_bams") or {}
                if any(
                    not sources.get(r)
                    or not Path(sources[r]).is_file()
                    or not Path(sources[r]).samefile(bam)
                    for r, bam in bams.items()
                ):
                    raise ValueError(f"Cached BAM mismatch: {path}")
                caches[sample, trid] = path
        else:
            local = folder / "local"
            local.mkdir()
            loci = {}
            for fields, info in read_records(
                child.get("candidate_vcf") or child["c3_vcf"]
            ):
                if info.get("TRID") and info.get("SVTYPE") in ("INS", "DEL"):
                    trid = file_component(decode_info_value(info, "TRID"))
                    location = (fields[0], *candidate_region(fields, info))
                    if loci.setdefault(trid, location) != location:
                        raise ValueError(f"Inconsistent intervals for {trid}")
            if not loci:
                empty.append(sample)
            elif not (config.get("trgt_directory") or child.get("native_vcf")):
                raise ValueError("Catalog loci require trgt_directory or a local cache")
            for trid, coords in loci.items():
                path = local / f"{trid}.json"
                caches[sample, trid] = path
                jobs.append(
                    (
                        allele_source(config, child, trid),
                        sample,
                        config["father"]["sample"],
                        config["mother"]["sample"],
                        trid,
                        *coords,
                        bams,
                        path,
                    )
                )
        samples.append(dict(sample=sample, local_directory=str(local)))
    state(out, "LOCAL_EVIDENCE", new_loci=len(jobs))
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(generate_local, jobs, chunksize=4):
            pass
    for sample, child in children.items():
        state(out, "C3_FILTER", sample=sample)
        folder = out / "children" / sample / "c3"
        folder.mkdir()
        selected = run_c3(child, config, folder, workers)
        paths = [p for (s, _), p in caches.items() if s == sample]
        retry_ref = (
            config["reference"]
            if config.get("multipath_catalog") or config.get("supplemental_review")
            else None
        )
        c3.extend(c3_events(sample, selected, paths, retry_reference=retry_ref))
    (out / "c3_audit.json").write_text(json.dumps(c3))
    fm = dict(samples=samples, c3_audit=str(out / "c3_audit.json"))
    (out / "finalize_manifest.json").write_text(json.dumps(fm, indent=2))
    return children, caches, empty


def _review_family(config, out, workers, rate, recompute):
    children, caches, empty = _prepare_family(config, out, workers, recompute)
    state(out, "FINALIZE")
    discovery = out / "discovery"
    counts = finalize(
        out / "finalize_manifest.json",
        discovery,
        rates=(rate,),
        workers=workers,
        minimum=config.get("minimum_variant_length", 50),
        empty_samples=empty,
    )
    family_id = config["father"]["sample"] + "__" + config["mother"]["sample"]
    with (discovery / "all_local_events.jsonl").open() as stream:
        local = [dict(json.loads(line), family_id=family_id) for line in stream]
    c3 = json.loads((discovery / "c3_evidence.json").read_text())
    short_links = {
        link
        for call in c3
        if call["type"] == "INS"
        and call["basis"] == "REFERENCE"
        and 30 <= call["length"] < 50
        for link in call["compatible_local_event_ids"]
    }
    grouped = {}
    selected = set()
    for event in local:
        check = event["evidence"][str(rate)]
        if check["status"] == "RULE_PASS" or check["incomplete_parents"]:
            selected.add(event["event_id"])
        if event["event_id"] in selected or event["event_id"] in short_links:
            grouped.setdefault((event["sample"], event["trid"]), []).append(event)
    jobs = [
        (
            caches[key],
            events,
            config["reference"],
            family_bams(config, children[key[0]]),
            rate,
            allele_source(config, children[key[0]], key[1]),
        )
        for key, events in grouped.items()
    ]
    state(out, "RAW_BAM_REVIEW", loci=len(jobs))
    reviewed = []
    refreshed = {}
    with (out / "review_read_evidence.jsonl").open("x") as target:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
            for events, raw in pool.map(review_job, jobs):
                for event in events:
                    refreshed[event["event_id"]] = event
                    if event["event_id"] in selected:
                        reviewed.append(event)
                print(
                    json.dumps(
                        dict(
                            sample=events[0]["sample"],
                            trid=events[0]["trid"],
                            reads=raw,
                        )
                    ),
                    file=target,
                )
    assign_tiers(reviewed, sibling_events=local)
    state(out, "C3_ONLY_RAW_BAM_REVIEW")
    # F05 can resolve a local parent-target signal only through its own
    # shifted-junction audit. Keep all family records, even non-passing ones.
    linked = []
    for event in local:
        fresh = refreshed.get(event["event_id"])
        if fresh is None:
            linked.append(event)
        elif event["event_id"] in selected:
            linked.append(fresh)
        else:
            linked.append(dict(event, evidence=fresh["evidence"]))
    refs = review_c3_only(c3, config, children, rate, workers, out, linked)
    if config.get("supplemental_review"):
        from .trio_supplement import reassess

        reviewed = reassess(reviewed, local, caches, config["reference"], c3, workers)
    reviewed.extend(refs)
    return (
        reviewed,
        counts[str(rate)]["rule_pass_events"],
        len(caches),
        len(c3),
        len(refs),
    )


TIER_FILES = {
    "HIGH_CONFIDENCE_CANDIDATE": "high_confidence_candidates.jsonl",
    "REVIEW_REQUIRED": "review_required.jsonl",
    "INSUFFICIENT_OR_CONFLICTING_EVIDENCE": "insufficient_or_conflicting.jsonl",
}


def _write_rows(path, rows):
    with path.open("x") as target:
        for row in rows:
            print(json.dumps(row), file=target)


def run(manifest, output, workers=16, rate=0.08, recompute_local=False):
    """Run a single family. A result directory is final only at COMPLETE."""
    if (
        not isinstance(rate, (float, int))
        or not 0 < rate < 1
        or isinstance(workers, bool)
        or not isinstance(workers, int)
        or workers < 1
    ):
        raise ValueError("Invalid rate/workers")
    config = json.loads(Path(manifest).read_text())
    validate(config, recompute_local)
    if config.get("supplemental_review") and rate != 0.08:
        raise ValueError("supplemental_review requires error rate 0.08")
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    state(out, "PREPARING")
    try:
        reviewed, passed, nlocal, nc3, nref = _review_family(
            config, out, workers, rate, recompute_local
        )
        from .trio_structural import review_pending, topology_counts

        pending = []
        for child in config["children"]:
            sample = child["sample"]
            path = out / "children" / sample / "c3" / "structural_pending.jsonl"
            with path.open() as stream:
                pending.extend(dict(json.loads(line), sample=sample) for line in stream)
        _write_rows(out / "structural_pending.jsonl", pending)
        state(out, "STRUCTURAL_JUNCTION_REVIEW", records=len(pending))
        structural = review_pending(pending, config, workers, out, rate)
        reviewed.extend(structural)
        if len({r["event_id"] for r in reviewed}) != len(reviewed):
            raise ValueError("Duplicate reviewed event ID; refusing to publish counts")
        tiers = {tier: [] for tier in TIER_FILES}
        for event in reviewed:
            event["variant_class"] = (
                "de_novo_SV"
                if event["type"] in ("INV", "DUP", "BND") or abs(event["delta"]) >= 50
                else "de_novo_indel"
            )
            tiers[event["tier"]].append(event)
        _write_rows(out / "all_reviewed.jsonl", reviewed)
        _write_rows(
            out / "origin_review.jsonl", (r for r in reviewed if "origin_review" in r)
        )
        _write_rows(
            out / "repeat_review.jsonl", (r for r in reviewed if "repeat_review" in r)
        )
        summary = dict(
            structural_reviewed_events=len(structural),
            structural_confidence_policy=config.get(
                "structural_confidence_policy", "audit"
            ),
            parent_topology_classes=topology_counts(structural),
            structural_pending_records=len(pending),
            structural_pending_types=dict(Counter(r["type"] for r in pending)),
            rule_pass_events=passed,
            local_files=nlocal,
            c3_representations=nc3,
            c3_only_reviewed=nref,
            tiers=dict(Counter(r["tier"] for r in reviewed)),
            per_sample={
                c["sample"]: dict(
                    Counter(r["tier"] for r in reviewed if r["sample"] == c["sample"])
                )
                for c in config["children"]
            },
            flags=dict(Counter(f for r in reviewed for f in r["audit_flags"])),
            origin_promotions=sum(r.get("evidence_route") == ROUTE for r in reviewed),
            repeat_rescues=sum(
                r.get("evidence_route") == "REPEAT_AWARE_RESCUE" for r in reviewed
            ),
            workers=workers,
            error_rate=rate,
            minimum_variant_length=config.get("minimum_variant_length", 50),
        )
        (out / "summary.json").write_text(json.dumps(summary, indent=2))
        provenance = dict(
            config=config,
            recompute_local=recompute_local,
            source_hashes={
                p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in Path(__file__).parent.glob("trio_*.py")
            },
        )
        native = [c for c in config["children"] if "native_vcf" in c]
        if native:
            from importlib.metadata import version

            from .trio_tr_consensus import consensus_engine

            provenance["native_tr"] = dict(
                caller="V5.2-A",
                extension=version("minisv-poa"),
                backend=consensus_engine().backend,
                vcf_sha256={
                    c["sample"]: hashlib.sha256(
                        Path(c["native_vcf"]).read_bytes()
                    ).hexdigest()
                    for c in native
                },
            )
        (out / "provenance.json").write_text(json.dumps(provenance, indent=2))
        with staged_outputs(*(out / f for f in TIER_FILES.values())) as files:
            for tier, path in zip(TIER_FILES, files):
                _write_rows(path, tiers[tier])
        state(out, "COMPLETE", **summary)
        return summary
    except Exception as error:
        state(out, "FAILED", error=str(error))
        raise
