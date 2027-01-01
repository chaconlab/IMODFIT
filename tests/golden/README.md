# Golden-output regression test

Fixed-seed runs of `imodfit`, compared by SHA-256 against `expected.sha256`.
The iMOD, iMORPH and iLMODE suites live in the IMOD repository and the
`nmacm` case in the NMA repository; together with this one they are the 61
hashes the merged repository checked before the split.

```
cmake -S . -B build && cmake --build build -j
tests/golden/check.sh                 # temporary work dir
tests/golden/check.sh /tmp/g          # chosen work dir
```

| Suite | Runs | Outputs checked |
|---|---|---|
| `imodfit` | `imodfit` fitting `1sx4A.pdb` into `1oel.ccp4`, once with each filtration method (`--filter 1`, `--filter 2`) | 10 |

Before hashing, `hash_outputs.sh` removes text that changes between runs:
wall-clock timings and absolute paths. Everything else (models, eigenvectors, trajectories,
scores, console output) must match exactly.

## Where the expected hashes come from

They were generated from the GCC build of the IMODFIT `refactor` branch
(as of the iMORPH merge, 2026-12-03) and have held unchanged through the merge with IMOD and the later
split.

## Scope

The hashes hold for the `*_gcc` binaries (GCC 13, reference BLAS/LAPACK,
ARPACK, FFTW3, x86-64). Other compilers, flags or math libraries (for
example the icpx/MKL builds) change floating-point results, so they need
their own manifest: run the suites, inspect the outputs, then regenerate it
with `hash_outputs.sh <out_dir> | LC_ALL=C sort -k2 > expected.sha256`.
