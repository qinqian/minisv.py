"""Select an engine before importing any SIMD-specific machine code."""
from importlib import import_module

from ._cpu import level


def _select(capability):
    if capability >= 2:
        return "avx2"
    if capability == 1:
        return "sse41"
    raise RuntimeError("Native TR consensus requires SSE4.1 or AVX2")


backend = _select(level())
_engine = import_module(f"._{backend}", __name__)


def poa(sequences, *, algorithm, genmsa):
    return _engine.poa(sequences, algorithm=algorithm, genmsa=genmsa)
