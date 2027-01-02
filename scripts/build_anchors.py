"""Build a reference census from the input candidates without family labels."""
import argparse
import json
import os
import subprocess
import tempfile
from pathlib import Path

import pysam

from minisv.trio_anchors import payload, reference_signature
from minisv.trio_pipeline import read_records


def sites(path):
    if path.suffix == ".json":
        for row in json.loads(path.read_text()):
            if (
                row["type"] == "INS"
                and row["basis"] == "REFERENCE"
                and row["length"] >= 50
            ):
                yield row["chrom"], row["pos0"] + len(row["ref"])
    else:
        for fields, info in read_records(path):
            if info.get("SVTYPE") == "INS":
                yield fields[0], int(fields[1]) - 1 + len(fields[3])


def build(ref, output, inputs, counter):
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    index = Path(str(ref) + ".fai")
    if index.stat().st_mtime_ns < ref.stat().st_mtime_ns:
        raise ValueError("Rebuild the FASTA index")
    with ref.open("rb") as f:
        if f.read(1) != b">":
            raise ValueError("Expected an uncompressed FASTA")
    signature = reference_signature(ref)
    points = {site for path in inputs for site in sites(path)}
    keys = set()
    with pysam.FastaFile(str(ref), filepath_index=str(index)) as fa:
        for chrom, pos in points:
            if not 6000 <= pos <= fa.get_reference_length(chrom) - 6000:
                continue
            for sign in (-1, 1):
                for offset in range(250, 951, 50):
                    mid = pos + sign * offset
                    k = fa.fetch(chrom, mid - 15, mid + 16).upper()
                    if len(k) == 31 and set(k) <= set("ACGT"):
                        keys.add(k)
    data = (
        subprocess.check_output(
            [str(counter.resolve()), str(ref)],
            input="\n".join(sorted(keys)) + "\n",
            text=True,
        )
        if keys
        else ""
    )
    counts = {}
    for line in data.splitlines():
        k, n = line.split()
        if k in counts or int(n) < 1:
            raise ValueError("Invalid reference count")
        counts[k] = int(n)
    if set(counts) != keys or signature != reference_signature(ref):
        raise ValueError("Incomplete count or reference changed while counting")
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "catalog.json"
        stage.write_text(json.dumps(payload(signature, counts), sort_keys=True) + "\n")
        os.link(stage, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counter", required=True, type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    build(args.reference, args.output, args.inputs, args.counter)
