"""Run against the installed wheel, optionally under qemu-x86_64 -cpu MODEL."""
import sys
from importlib import import_module

expected = {"Haswell": "avx2", "Nehalem": "sse41", "qemu64": None}
cpu = sys.argv[1] if len(sys.argv) > 1 else None
if not __debug__:
    raise RuntimeError("Run the checks without -O")
try:
    engine = import_module("minisv_poa")
except RuntimeError as error:
    if cpu != "qemu64" or "requires SSE4.1" not in str(error):
        raise
    assert not any(k in sys.modules for k in ("minisv_poa._avx2", "minisv_poa._sse41"))
    print(cpu, "unsupported CPU rejected before SIMD import")
    sys.exit(0)
if cpu:
    assert engine.backend == expected[cpu]
for mode, module in (("avx2", "_avx2"), ("sse41", "_sse41")):
    assert ("minisv_poa." + module in sys.modules) == (mode == engine.backend)
assert engine.poa(["ACGT", "ACGT", "ACT"], algorithm=1, genmsa=False) == ("ACGT", [])
for panel in (["A"] * 16, ["ACGT" * 1024]):
    assert engine.poa(panel, algorithm=1, genmsa=False) == (panel[0], [])
for seq, algorithm, msa in [
    ([], 1, False),
    ([""], 1, False),
    (["X"], 1, False),
    (["AC\x00GT"], 1, False),
    (["A"], 2**32 + 1, False),
    (["A" * 4097], 1, False),
    (["A"] * 17, 1, False),
    (["AC"], 0, False),
    (["AC"], True, False),
    (["AC"], 1, True),
    ("AC", 1, False),
    ([b"AC"], 1, False),
]:
    try:
        engine.poa(seq, algorithm=algorithm, genmsa=msa)
    except ValueError:
        continue
    raise AssertionError("invalid panel accepted")
print(cpu or "host", engine.backend, "PASS")
