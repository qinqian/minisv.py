# MiniSV native TR consensus

This optional Linux x86-64 wheel contains the Cython bridge and two separately compiled versions of [minipoa v1.4.3](https://github.com/NCl3-lhd/minipoa/releases/tag/v1.4.3). The CMake project in that source archive reports 1.4.2. The archive digest below identifies the build input. MiniSV and its TRGT path install independently.

Use CPython 3.12 with development headers, GCC and G++, CMake, GNU patch, zlib development files and OpenMP. From the repository root, with a new scratch directory, run

```sh
python -m pip install .
scratch=$(mktemp -d)
export MINIPOA_ARCHIVE="$scratch/minipoa-v1.4.3.tar.gz"
curl -fLsS --retry 3 https://codeload.github.com/NCl3-lhd/minipoa/tar.gz/refs/tags/v1.4.3 -o "$MINIPOA_ARCHIVE"
python -m pip wheel --no-deps -w "$scratch" ./native_tr
python -m pip install "$scratch"/minisv_poa-*.whl
python -P native_tr/check_engine.py
```

For offline builds set `MINIPOA_ARCHIVE` to an existing absolute path and use a local wheelhouse for the PEP 517 requirements. The builder never downloads the archive. It verifies SHA-256 `810f8a2b850941472745ec5f972f969d1bf882987bc3fa59af28d3b31bfef02b` before extraction and applies `safety.patch` in a temporary directory. The patch caps the alignment scratch allocation at 3 GiB per buffer, clears the released pointer and turns two traceback exits into exceptions. See `LICENSE.minipoa`.

The baseline CPU probe runs before the SIMD module import. It chooses AVX2 when available, otherwise SSE4.1. Upstream calls the latter build option ENABLE_SSE2 even though it uses SSE4.1 instructions. Lower levels fail explicitly. Use the normal compiler flags of the target Python distribution and avoid host-specific flags such as `-march=native`. Distribute wheels only to systems with a compatible Python ABI, glibc, libstdc++, zlib and OpenMP runtime.

The wrapper implements only the consensus call used by the reads-only TR path. It accepts 1–16 nonempty ACGTN strings of up to 4,096 bases, algorithm 1 and genmsa disabled. It preserves the supplied order. It never switches to a different consensus algorithm on failure.

See [the family workflow](../docs/DENOVO.md) for preparing and reviewing native candidates.
