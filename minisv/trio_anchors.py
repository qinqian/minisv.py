"""Bind a reference 31-mer census to the indexed FASTA used in review."""
import hashlib
import json
import re
from functools import lru_cache
from pathlib import Path

from .trio_repeat_alleles import Hold, require


def _identity(path):
    st = path.stat()
    return (
        str(path.resolve()),
        st.st_size,
        st.st_mtime_ns,
        st.st_ctime_ns,
        st.st_dev,
        st.st_ino,
    )


@lru_cache(maxsize=4)
def _fingerprint(identity):
    path = Path(identity[0])
    with path.open("rb") as src:
        value = hashlib.file_digest(src, "sha256").hexdigest()
    require(_identity(path) == identity, "STALE_CENSUS")
    return value


def reference_signature(ref):
    path = _identity(Path(ref))
    return dict(
        reference=path[0],
        size=path[1],
        mtime_ns=path[2],
        fasta_sha256=_fingerprint(path),
        fai_sha256=_fingerprint(_identity(Path(str(ref) + ".fai"))),
    )


def payload(signature, counts):
    digest = hashlib.sha256(json.dumps(counts, sort_keys=True).encode()).hexdigest()
    return dict(signature, counts=counts, counts_sha256=digest)


def _unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs), "INVALID_CENSUS")
    return d


@lru_cache(maxsize=2)
def _parse(identity):
    try:
        with open(identity[0]) as f:
            data = json.load(f, object_pairs_hook=_unique)
    except ValueError as exc:
        raise Hold("INVALID_CENSUS") from exc
    require(isinstance(data, dict), "INVALID_CENSUS")
    counts = data.get("counts")
    require(
        isinstance(counts, dict)
        and all(
            re.fullmatch("[ACGT]{31}", k)
            and isinstance(v, int)
            and not isinstance(v, bool)
            and v > 0
            for k, v in counts.items()
        ),
        "INVALID_CENSUS",
    )
    require(
        data.get("counts_sha256") == payload({}, counts)["counts_sha256"],
        "INVALID_CENSUS",
    )
    return data


def load_catalog(path, ref):
    """Validate once per file revision. No output or index creation."""
    try:
        data = _parse(_identity(Path(path)))
        require(
            all(data.get(k) == v for k, v in reference_signature(ref).items()),
            "STALE_CENSUS",
        )
        return data
    except OSError as exc:
        raise Hold("UNREADABLE_CENSUS") from exc
