"""Shared VCF text encoding and output-path checks for trio candidates."""

import os
from contextlib import ExitStack, contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote, unquote


def parse_info(raw, context):
    """Validate every key, including flag-only tags, before normalization."""
    seen = set()
    info = {}
    for item in raw.split(";"):
        if item in ("", "."):
            continue
        key, separator, value = item.partition("=")
        if key in seen:
            raise ValueError(f"{context}: duplicate INFO field {key}")
        seen.add(key)
        if separator:
            info[key] = value
    return info


def encode_info_value(value):
    """Escape one INFO string, including commas inside a molecule name."""
    return quote(value, safe="/._-:")


def decode_info_value(info, key):
    value = info.get(key, "")
    return unquote(value) if info.get("MINISV_INFO_ENCODING") == "percent" else value


def read_names(info):
    """Split the VCF list before decoding each name; preserve legacy percent signs."""
    names = set(info.get("RNAMES", "").split(",")) - {"", "."}
    if info.get("MINISV_INFO_ENCODING") == "percent":
        names = {unquote(name) for name in names}
    return names


def bam_input_paths(bam):
    """Include both index naming conventions used for indexed BAM reads."""
    bam = Path(bam)
    return [
        bam,
        Path(f"{bam}.bai"),
        bam.with_suffix(".bai"),
        Path(f"{bam}.csi"),
        bam.with_suffix(".csi"),
    ]


def validate_output_paths(inputs, outputs):
    """Reject direct, symlink and hard-link aliases before creating any output."""
    inputs = [Path(path) for path in inputs]
    outputs = [Path(path) for path in outputs]
    for index, output in enumerate(outputs):
        for other in inputs + outputs[:index]:
            same_path = output.resolve() == other.resolve()
            same_file = (
                output.exists() and other.exists() and os.path.samefile(output, other)
            )
            if same_path or same_file:
                raise ValueError(f"Output collision: {output} aliases {other}")

        if output.exists() and not output.is_file():
            raise ValueError(f"Expected a regular output file: {output}")


@contextmanager
def staged_outputs(*outputs):
    """Publish each file by same-filesystem rename after all writers succeed."""
    with ExitStack() as stack:
        staged = []
        for output in map(Path, outputs):
            folder = stack.enter_context(
                TemporaryDirectory(dir=output.parent, prefix=".minisv-")
            )
            staged.append(Path(folder) / output.name)
        yield staged
        for source, destination in zip(staged, outputs):
            source.replace(destination)
