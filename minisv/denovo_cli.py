"""Public interface for the de novo specialization of Minisv."""
import csv
import json
from pathlib import Path

import rich_click as click


@click.group("denovo", help="Family de novo SV discovery and sequence review.")
def cli():
    pass


@cli.command("init")
@click.option("--output", "-o", required=True, type=click.Path(path_type=Path))
@click.option("--father", default="father", show_default=True)
@click.option("--mother", default="mother", show_default=True)
@click.option("--child", multiple=True, default=("child",), show_default=True)
def init_manifest(output, father, mother, child):
    """Write a family manifest template; repeat --child for siblings."""
    names = [father, mother, *child]
    if len(names) != len(set(names)) or any(
        not s or any(c in s for c in "/\\\t\n ") or s in (".", "..") for s in names
    ):
        raise click.ClickException(
            "Use unique sample identifiers without whitespace or path separators"
        )
    config = dict(
        reference="/data/reference/ref.fa",
        father=dict(sample=father, bam=f"/data/bam/{father}.bam"),
        mother=dict(sample=mother, bam=f"/data/bam/{mother}.bam"),
        trgt_directory="/data/trgt",
        minimum_variant_length=50,
        minimap2="minimap2",
        parent_haplotype_alignments={
            f"{role}{i}": dict(
                fasta=f"/data/assembly/{sample}.hap{hap}.fa",
                paf=f"/data/assembly/{sample}.hap{hap}.paf",
            )
            for role, sample in (("F", father), ("M", mother))
            for i, hap in enumerate((1, 2))
        },
        parent_assemblies=[
            f"/data/assembly/{s}.hap{h}.fa" for s in (father, mother) for h in (1, 2)
        ],
        children=[
            dict(
                sample=s,
                bam=f"/data/bam/{s}.bam",
                candidate_vcfs=[
                    f"/data/candidates/{s}.{caller}.minisv.vcf"
                    for caller in ("sniffles2", "longcallD")
                ],
                trgt_signal=f"/data/trgt/{s}.trgt_denovo.tsv",
            )
            for s in child
        ],
    )
    try:
        with output.open("x") as target:
            json.dump(config, target, indent=2)
            target.write("\n")
    except OSError as error:
        raise click.ClickException(str(error)) from error
    click.echo(str(output))


@cli.command("check")
@click.option(
    "--manifest", "-m", required=True, type=click.Path(exists=True, path_type=Path)
)
def check_manifest(manifest):
    """Check family inputs, BAM/reference agreement and alignment tools."""
    from .trio_pipeline import validate

    try:
        config = json.loads(manifest.read_text())
        validate(config)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(json.dumps(dict(status="OK", children=len(config["children"]))))


@cli.command("prepare-native")
@click.option(
    "-m",
    "--manifest",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option("--child", required=True)
@click.option(
    "--catalog",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option("-o", "--output", required=True, type=click.Path(path_type=Path))
def prepare_native(manifest, child, catalog, output):
    """Write native TR candidates for one child from callable autosomal BED intervals."""
    from .trio_tr_candidates import prepare

    try:
        count = prepare(json.loads(manifest.read_text()), child, catalog, output)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(json.dumps({"sample": child, "records": count}))


@cli.command("prepare-phase")
@click.option(
    "-m",
    "--manifest",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option(
    "--father-phased", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
@click.option(
    "--mother-phased", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
@click.option("-o", "--output", required=True, type=click.Path(path_type=Path))
def prepare_phase_command(manifest, father_phased, mother_phased, output):
    """Transfer verified parental HP/PS from matched BAMs into a new family run."""
    from .trio_parent_phase import prepare_phase

    try:
        result = prepare_phase(manifest, output, father_phased, mother_phased)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(json.dumps(result, indent=2))


@cli.command("run")
@click.option(
    "-m",
    "--manifest",
    required=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
)
@click.option("-o", "--output", required=True, type=click.Path(path_type=Path))
@click.option("--workers", default=16, show_default=True, type=click.IntRange(min=1))
@click.option("--error-rate", default=0.08, show_default=True, type=float)
@click.option(
    "--recompute-local",
    is_flag=True,
    help="Regenerate local evidence from native TR or indexed TRGT inputs.",
)
def run_command(manifest, output, workers, error_rate, recompute_local):
    """Review one family in a new output directory."""
    from .trio_pipeline import run

    try:
        summary = run(manifest, output, workers, error_rate, recompute_local)
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(json.dumps(summary, indent=2))


@cli.command("export")
@click.option(
    "--input",
    "-i",
    "source",
    required=True,
    type=click.Path(exists=True, path_type=Path),
)
@click.option("--output", "-o", required=True, type=click.Path(path_type=Path))
def export_events(source, output):
    """Export reviewed family JSONL events to a compact TSV."""
    fields = [
        "event_id",
        "sample",
        "chrom",
        "start",
        "end",
        "type",
        "delta",
        "basis",
        "tier",
        "variant_class",
        "evidence_route",
        "origin_ambiguous",
        "child_specific",
        "father_target",
        "mother_target",
        "c3_associated",
        "audit_flags",
        "junctions",
        "parent_topology",
        "structural_eligible",
    ]
    from .trio_vcf import validate_output_paths

    try:
        validate_output_paths([source], [output])
        # Exclusive creation protects input files and existing exports.
        with source.open() as stream, output.open("x", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for line in stream:
                if not line.strip():
                    continue
                event = json.loads(line)
                row = {key: event.get(key, "") for key in fields[:12]}
                support = event.get("flank_recheck", {})
                structural = event.get("structural_confidence", {})
                row.update(
                    junctions=json.dumps(event["junctions"])
                    if event.get("junctions")
                    else "",
                    parent_topology=structural.get("parent_topology", {}).get(
                        "classification", ""
                    ),
                    structural_eligible=structural.get("eligible_high_confidence", ""),
                    child_specific=support.get("C", {}).get("specific", ""),
                    father_target=support.get("F", {}).get("target", ""),
                    mother_target=support.get("M", {}).get("target", ""),
                    c3_associated=bool(event.get("c3_event_ids")),
                    audit_flags=",".join(event.get("audit_flags", [])),
                )
                writer.writerow(row)
    except (OSError, ValueError) as error:
        raise click.ClickException(str(error)) from error


@cli.command("structural")
@click.option(
    "--manifest", "-m", required=True, type=click.Path(exists=True, path_type=Path)
)
@click.option("--output", "-o", required=True, type=click.Path(path_type=Path))
@click.option("--workers", default=8, type=click.IntRange(min=1), show_default=True)
@click.option(
    "--rate",
    default=0.08,
    type=click.FloatRange(min=0, max=1, min_open=True, max_open=True),
)
def structural_review(manifest, output, workers, rate):
    """Review INV/DUP/BND junctions from caller VCFs and indexed trio BAMs."""
    from .trio_structural import run_manifest

    try:
        result = run_manifest(manifest, output, workers, rate)
    except (ValueError, KeyError, TypeError, OSError) as error:
        raise click.ClickException(str(error)) from error
    click.echo(json.dumps(result))
