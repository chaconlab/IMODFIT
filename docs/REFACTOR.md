# Refactor record: IMODFIT

At the start of the refactor IMODFIT was a self-contained program plus every library it
links: `src/nmafit` (the iMODFIT/iMORPH engine), `src/pdb2vol`, `src/voltool`, `src/rmsd`,
`src/pdb`, and the shared libraries `libtools`, `libpdb`, `libvolume`, `libnma`, `libnmafit`,
`libgausscorr`, together with two vendored command-line parsers (`src/cmdl` and a copy of
upstream TCLAP in `src/tclap`). It was built by the Eclipse CDT generated makefiles of one
`Release_*` directory per configuration, driven by `compile_imodfit.sh`. It is now a thin
consumer: the only source it carries is `src/montool`, and the libraries, the command-line
parser and the sources of `imodfit`, `pdb2vol`, `voltool`, `rmsd` and `pdbtool` all come from
[chaconlib](https://github.com/chaconlab/chaconlib) at a pinned commit, built by one
`CMakeLists.txt` in two flavors. Between those two states the repository also held the merged
iMOD + iMORPH tree (2026-12-03 to 2026-12-21) and gave those tools back to the IMOD and NMA
repositories. Everything was done under the rule that no step may change an output: each one
reproduced the golden hashes.

## Baseline

| | |
|---|---|
| Original state | `12fcebb` (2024-08-12, "version 1.0", last upstream commit before the refactor; first commit `09cd03e`, 2024-06-20) |
| Build before | Eclipse CDT generated makefiles, one `Release_*` directory per configuration (`makefile`, `objects.mk`, `sources.mk`, `subdir.mk`), driven by `compile_imodfit.sh`; `.cproject`/`.project`/`.settings` project metadata |
| Version now | `main` `c21a0b5` |
| chaconlib pin | `b50a8ba` (`IMOD_CHACONLIB_TAG`) |

## What moved out

| What | Where | Why | Commit |
|---|---|---|---|
| `src/libtools`, `src/libpdb`, `src/libvolume`, `src/libnma`, `src/libnmafit`, `src/libgausscorr` | chaconlib (`src/libtools`, `src/libpdb`, `src/libvolume`, `src/libnma`, `src/libnmafit`) | one copy of every shared library for all chaconlab programs; compiled here with the same flags, so the objects are unchanged | `9103983` |
| `src/cmdl`, `src/tclap` | chaconlib, then upstream TCLAP 1.2.5 fetched by chaconlib (`chacon::cli`) | one command-line parser for the whole family | `9103983`, `7152b48` |
| `src/nmafit/nmafit.cpp` (iMORPH front end), `src/rmsd`, `src/pdb` | chaconlib `apps/nmafit`, `apps/rmsd`, `apps/pdb`; iMORPH itself is built by IMOD from the same source without `-DFITTING` | IMOD and IMODFIT are sibling applications on chaconlib; neither fetches the other | `7f44886`, `aef476d` |
| `src/pdb2vol` | chaconlib `apps/pdb2vol` | byte-identical to FRODOCK's copy | `439a112` |
| `src/voltool` | chaconlib `apps/voltool` | ADP_EM builds it too | `00acd69` |
| `imode`, `imc`, `imove`, `imodview`, `defprot`, `pcatool`, `pdbtool`, `rmsd`, iMORPH | IMOD | they arrived with the 2026-12-03 merge of iMOD and iMORPH and left when the family was split | `7f44886` |
| `nmacm`, `nmatool` | NMA | Cartesian NMA got its own repository | `7f44886` |
| `imorph_test/`, `bin/imorph_*`, the CCMV morphing assets | IMOD | they belong to iMORPH | `7f44886` |
| `libgausscorr` | deleted from chaconlib (`173e00d`) | no program links it any more | `1e824eb` |
| `Release_*` directories, `.cproject`, `.project`, `.settings`, the Eclipse-generated `.gitignore` placeholders | deleted | replaced by `CMakeLists.txt` | `afff535`, `3ff9d61` |

`src/montool` is the one program source that stayed. It came from the frozen sbg tree, which
had no build configuration for it, and is an optional extra here.

## Build system

One `CMakeLists.txt` (CMake 3.16 minimum) configures out-of-source and produces two flavors.
Compile flags, defines and link lines are given per target, transcribed from the old
`subdir.mk` files rather than applied globally, so the per-module differences of the old build
survive. `CMAKE_CXX_FLAGS_RELEASE` and friends are emptied so CMake does not add `-DNDEBUG`,
which the old builds never defined and which would remove every `assert()` in the tree.

Options that exist to protect the numbers:

- `IMOD_USE_ENV_FLAGS` is `OFF` by default and unsets `CXXFLAGS`, `CFLAGS`, `CPPFLAGS` and
  `LDFLAGS` **before** `project()`, because `project()` reads the environment during compiler
  detection and an unset placed below it would be inert. An active conda environment exports
  those variables, and a leaked `-march=native` changes results.
- `IMOD_INTEL` looks for `icpx` before `project()` and then asserts, after `project()`, that
  `CMAKE_CXX_COMPILER_ID` is `IntelLLVM`. Without the second check,
  `-DIMOD_INTEL=ON -DCMAKE_CXX_COMPILER=<g++>` would configure, print the Intel toolchain and
  apply the Intel flags while compiling with the wrong compiler.
- The Intel flavor adds `-fp-model=precise`. icpx defaults to `-fp-model=fast`, which reorders
  floating-point arithmetic (`c3c4521`).
- The ten `-U_FORTIFY_SOURCE` applications copied from the old `subdir.mk` files were dropped
  (`afff535`). They were a workaround: `Element::sym` was a `char[2]` holding a two-character
  symbol plus its NUL, so a fortified `libpdb` aborted before `main`. The overflow is fixed in
  source in `ccf9246`, so keeping the flag would only hide the next overflow of the same kind.

Executables are written to the tracked `bin/` and static libraries to `<build dir>/lib`. There
is no `IMOD_BIN_DIR`: every build tree against this source writes the same names into the same
`bin/`, so a verification build should run from a copy of the repository if the shipped
binaries must stay untouched.

`compile.sh [gcc|intel] [cmake args...]` and `compile_imodfit.sh [gcc|intel] [cmake args...]`
are thin wrappers over the same configure and build commands (the latter builds the
`imodfit_all` convenience target, the set of tools the old script produced). Extra arguments
are forwarded to the configure step.

## Code changes

Most of the code this repository used to carry now lives in chaconlib, so its own history is
mostly build and ownership moves. What its history shows:

| Kind | Commits |
|---|---|
| Build system replaced by CMake, Eclipse metadata and generated `.gitignore` files removed | `afff535`, `3ff9d61`, `2bddba6` |
| GCC build configurations added for tools that only had Intel ones, and `compile_imodfit.sh` made usable (create `lib/` and `bin/`, skip directories without a makefile, report failures) | `63850ff`, `5b44050` |
| Memory errors, undefined behaviour and `printf` mismatches fixed (found with GCC 13, glibc FORTIFY and ASan/UBSan runs) | `ccf9246` |
| Sources moved to chaconlib; repository reduced to the iMODFIT tools | `9103983`, `7f44886`, `aef476d`, `439a112`, `00acd69` |
| Commented-out code removed (token-identical once comments are stripped) | `0ed58e4` |
| Unused variables and dead assignments removed | `0d4168e` |
| Command-line parser unified on `chacon::cli` (upstream TCLAP 1.2.5) | `7152b48` |
| `montool` `main()` split: target threshold/crop, resize, and the model projection plus correlation tail moved out verbatim (204 lines to 130) | `8bb030f` |
| Intel flavor corrected: `-fp-model=precise` | `c3c4521` |
| Shipped binaries rebuilt from the current sources with a clean environment | `2bddba6`, `f2055a0`, `cdc544b`, `1f3f4a1`, `228880f`, `72f7dd6`, `c21a0b5` |

## Behaviour changes

Every change below can alter an output. The golden manifest (`tests/golden/expected.sha256`,
10 hashes) was not regenerated at any point in the refactor: the fixes either affect cases the
suite does not cover, or were already in the tree when the manifest was first written.

| Change | Commit | Effect and reference |
|---|---|---|
| `nmafit.cpp`: `delta_avgscore` was written to the score file before its first assignment | `ccf9246` | `D_Score_Avg` goes from an uninitialised value to `0`. Recorded in `VERIFICATION.md`: the four `f_score.txt` are the only files that differ from the original. The manifest was created afterwards (`254bd2e`) and already holds the fixed value |
| `nmafit.cpp`: the CA model's 6D pose refinement used the weights profile of the coarse-grained model on the N,CA,C selections, reading past the end of the array | `ccf9246` | CA-model morphing trajectories change. iMODFIT's own golden cases use `-m 2` and are unaffected |
| `montool`: `convoluteK_nopad` takes the kernel width and derives its border; both call sites passed the border, so the border became 0 and only `kernel[0]` was applied | `63ebca4`, `0b93434` | The `--segment` path produced an all-zero filtered volume and then crashed in `FOPS::crop` with negative dimensions (exit 139). The default and `--table` correlation values change: for `1sx4A`/`1oel` at `--res 6` from `-nan` to a number, at `--res 10` from `0.634929` to `0.718293`. `montool` has no golden case |
| chaconlib `c959fc8`: a residue without the atoms `-m 1` needs, or an input that already is a C5 model, ends with an error | `e2ea144` | crash or NaN modes become a clear error |
| chaconlib `88f39dd`: heap overflow in `libpdb` with long file paths, two crashes of the CA model | `6b8f6b4` | crash becomes a correct run |
| chaconlib `c7ebb32`: path length limits removed from `pdb2vol`, `pdbtool`, `voltool`, `rmsd`; overflow for a file without extension in a directory whose name contains a dot | `cec0921` | long paths work; short paths unchanged |
| chaconlib `173e00d`: sources and headers no program links are deleted | `1e824eb` | no output change |
| chaconlib `79eb2c7`: fixes from the review of the tools and file formats; an MRC map off the grid changes its start indices | `db1337c` | listed in the chaconlib commit |
| chaconlib `3d6bd68`, `a152fa3`, `b50a8ba`: bug fixes and Ile/Val angles; `diag`, `writeCharge`, `writeVDW`/`writeELE`; the `vwMCA3x` body boundary of the N,CA,C model | `a75f0cd`, `2a14167`, `f04fb3a` | each pin was taken only after the golden run passed |
| Shipped Intel binaries rebuilt with `-fp-model=precise` | `1f3f4a1` | against g++ the golden correlations are the same and the fitted coordinates agree to 0.002 A; the binaries now need GLIBC 2.38 and MKL 2026 |

## Bugs left in place

This repository has no `ISSUES.md`: the defects found in the code it carried were fixed in the
same pass that recorded them (`ccf9246`), and the verdicts for every shared file whose copies
had diverged are in `chaconlib/DIVERGENCES.md`. Two things are deliberate rather than
overlooked. The golden harness derives its case list from the outputs it actually produces, so
the reported count is not self-policing; the note in `tests/golden/README.md` says so and names
the hardening step that is still missing. And `montool` is built only in the GCC flavor and has
no golden case, so the correlation change of `0b93434` is backed by the direct comparison
recorded in that commit, not by the suite.

## How the refactor was verified

See `VERIFICATION.md`. In short: the original was `main` at `12fcebb`, built with
`compile_imodfit.sh` (the g++ wrapper with `-D_FORTIFY_SOURCE=0`), and compared against HEAD on
fixed commands: `imodfit 1sx4A.pdb 1oel.ccp4` (the golden cases `--filter 1` and `--filter 2`
with seed 7 and 1500 iterations, plus seeds 11 and 12 with 800 and 600 iterations), `pdb2vol`
twice, `rmsd`, and `voltool` three times. 58 of 62 files are identical; the four that differ
are `f_score.txt`, where only column `D_Score_Avg` changes (uninitialised in the original, `0`
in HEAD). The owner considers the refactor correct. The standing regression check is
`tests/golden/check.sh`: two fixed-seed `imodfit` runs, 10 output hashes, with wall-clock
timings and absolute paths normalised before hashing.

Not covered by that comparison: the Intel/MKL flavor beyond the golden cases, `montool` (no
golden case, and its correlation output changed), and any input outside the test data.

## Records elsewhere

- `../chaconlib/REPO_DESIGN.md`: repository layout, placement rules, pin table.
- `../chaconlib/DIVERGENCES.md`: verdict for every shared file whose copies had diverged.
- `VERIFICATION.md`: this repository's comparison against the original program.
- `tests/golden/README.md`: what the golden suite runs and where its hashes come from.
- `ISSUES.md`: does not exist in this repository.

## Fresh clone check (2026-12-30)

Checked on a machine that had never held this code: a login node of the Ladon cluster,
AlmaLinux 9.9, CMake 3.31.8, g++ 11.5.0. Cloned from the public remote at `c21a0b5`, then the
quick start as this README writes it, and then the quick-start example with the binary that build
produced. Configure was given `-DCMAKE_PREFIX_PATH=<prefix>` because the node ships no development
packages for FFTW3, LAPACK/BLAS, ARPACK or NLopt; that prefix came from conda-forge, and running
the programs needed its `lib` on `LD_LIBRARY_PATH`. Result: the default build exits 0 and produces 41 executables. The quick-start fitting (`imodfit_test/1sx4A.pdb` into `imodfit_test/1oel.ccp4`, `-i 200 --filter 1`) exits 0 and writes the fitted model, the score file and the log.
