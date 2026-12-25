# Verification guide

This guide accompanies Section 9 of the paper, which explains which checks are proofs, which are reproductions and
which are fault tests. Section 10 of the paper lists the mathematical dependencies.

Every command runs offline from inside or outside the extracted folder (paths with spaces are supported), with
Python 3.10+, `-I -B`, and assertions enabled. Disabled assertions (`-O`, `-OO`) are rejected. No files are written
inside the package directory; `--json-out` must point strictly outside it.

## Entry point and file identity

`reader.py` is the single entry point; `integrity.py` checks the files against `SHA256SUMS`.
`integrity.py` excludes only the
root `.git` directory/file and `__pycache__` caches, so a fresh Git checkout passes cleanly. It rejects omitted,
repeated, malformed, escaping, absolute, drive-letter, backslash, symlink, missing, altered, and unlisted files.

**Important:** A passing `identity` check confirms byte identity against `SHA256SUMS` only. It proves no theorem.

## Exit codes and stage statuses

- Status values in JSON receipts: `PASS`, `FAIL`, `INCOMPLETE`, `OPTIONAL_SKIPPED`.
- Exit codes:
  - `0`: `PASS` (all requested stages passed).
  - `1`: `FAIL` (failed stage, disabled assertions, or uncaught fault).
  - `2`: Usage error, `--json-out` inside package, or failure of the standalone `identity` stage.
  - `3`: `INCOMPLETE` (missing required compiler/library, partial `--only` region subset, or `--skip-compiled`).

## What each stage verifies

| Stage | Kind | What is verified |
| --- | --- | --- |
| `identity` | `IDENTITY_ONLY` | Every file matches `SHA256SUMS` with no missing, altered, duplicate, symlink, or unlisted files. |
| `example` | `LIVE_EXACT` | The three exceptional Conway–Sloane pairs in Gram scale `G/6`: trace-of-square invariant `J` at cutoff 70 computed by two independent formulas (ambient outer-product trace and basis-coordinate LDL^T trace), explicit unimodular row maps (`det = ±1`) proving the repeated classes, distinct determinants at minimum 24 separating the three spectra up to scale, two-shell absolute inner products in class order `(0,1,2)`, and the cutoff-69 collision warning showing short prefixes cannot prove exhaustion. |
| `quick` | `LIVE_EXACT` | Runs `example`, plus `family/regions.py tables` (printed joins, 9 indecomposability witnesses, 24 permutation symmetries, 18 inline bank matrices matched to printed examples, 225 kernel comparisons per triple, 6 primitive odd parents with `|Aut P| = 2`, 624 signed-series exclusions leaving only `(1,1,1,1)`), `reader_core/boundary.py` (6,400-cell exact product decomposition of `[1,∞)^3`, 7 cap certificates, strictness checks), `reader_core/pencil_controls.py` (mergers at `-1, 1, 3, 5, 7`, nonmerger at `0`, outside slope `-12/5` reduced by `H` to `11/3`, det-25,600 foil at `(1,3)`, and closed-window placement tiling over `pencil/FULL.json`), `pencil/map_check.py` (38 symbolic maps, 208 scalar restarts, 827 mapped / 23 rejected at `k = 4`, det-25,600 foil at `p = (1,3)`), and `middlemix/attach.py` (gluing on supplied lists: 9 dual, 21 top, 1,186 pos, 1,441 neg). |
| `native` | `REGENERATED_AND_WITNESS` | Runs `quick`, plus pure-Python regeneration of `pencil/window.py` (`FULL.json`: 1,463 rank-4 interval nodes, 38 simultaneous maps, 5 merger slopes `-1, 1, 3, 5, 7`, 208 scalar restarts, 50,202 complete Grams), `height/verify.py` (`CONE.json`: 2,825 cones, max reach `531/14 < 38`, special `(1,3,c)` branch), and `middlemix/resolve.py dual top pos neg` (the four continuous-centre reductions). |
| `compiled` | `REGENERATED_AND_WITNESS` | Compiles `family/wide/tails.cpp` (`g++ -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp -D_GLIBCXX_ASSERTIONS -lgmpxx -lgmp`; add `--sanitize` for UBSan), replays all 7 closed boxes (60,684,573 rank-4 symbolic nodes, 4,833 layer tests, 3,816,942 primitive ray entries, 11,628,007 basis-choice maps, 13 deduplicated-per-region `open.tsv` rows), verifies raw output SHA-256 digests, and re-runs `family/second/isolated.cpp` on those 3,816,942 rays. |
| `other` | `REGENERATED_AND_WITNESS` | Compiles `family/second/hull.cpp` and `wide.cpp` (`g++ -O3 -Wall -Wextra -Werror -std=c++17 -D_GLIBCXX_ASSERTIONS -fopenmp`, no GMP), merges each box's 6 tetrahedra into one root cone, independently clips every opposite pair with 2D monotone-chain convex hulls, rebuilds all 7 covers (79,966,680 rank-4 nodes, 4,663,407 primitive ray entries), verifies exact uncompressed digests, and checks all 4,663,407 entries with `wide.cpp`. |
| `damage` | `ADVERSE_TEST` | Copies the package to disposable temporary directories and verifies mathematical rejection *after* `SHA256SUMS` has been re-hashed (hash bypass): damaged sign characteristic, damaged unimodular row map, damaged kernel isometry, omitted simultaneous tie (105 pencil), wrong strict-vs-weak inequality (height), truncated regions (height `< 37`; pencil interval cap `16`, scalar cap `24`, half-interval), inconsistent multiplicity (`REGIONS.json`), inconsistent uncompressed digest (`cc1_open.tsv.gz`), missing sign direction (Conway–Sloane and 105 pencil), prematurely stopped node caps, missing compiler (`INCOMPLETE`), disabled assertions (`-O`), refused inside-package output, `prereqs`/`OPTIONAL_SKIPPED` policy, cutoff-69 collision, boundary strictness and open-top gap faults (`box7_open_top`, `box6_open_top`, `cap_weak`, `proj_weak`), 105 closed-window placement coverage gap fault, positive rejection of all 9 long-prefix false competitors (vectors, member versus candidate: `(7,19,41,229)` at 2080: 2 versus 4; `(1,3,45,63)` at 784: 14 versus 12; 105 `(1,3)` det-25,600 foil at 28: 6 versus 8), and `integrity.py` fault checks (including `.git` allowed). |

## What one entry counts

- In `compiled` and `other`, one "scalar entry" (3,816,942 primary; 4,663,407 alternate) is a primitive positive
  integer weight tuple `(a, b, c, d)` emitted when a symbolic branch shrinks to dimension 1. Entries overlap across
  the 7 closed boxes and are neither globally distinct weight tuples nor isometry classes.
- Map counts (11,628,007 primary; 14,153,017 alternate) count mapped basis choices, not classes.
- In `family/wide/cc*_open.tsv.gz`, entries are stored as twice the Gram matrix (`2G`). The 13 rows consist of
  5 third-class presentations (3 in region 1, 2 in region 3) and 8 false candidates (2 at `(7,19,41,229)` in
  region 1, 6 at `(1,3,45,63)` in region 6), all resolved exactly in `family/positive.py`.

## Shared assumptions and trust boundary

Both compiled routes share the same mathematical architecture (unbounded-ratio reductions including the cited real
ternary cutoff theorem, the greedy-basis/saturation lemma, the generator-ellipsoid union rule, weak-minimum
pruning, and the same 7 closed boxes) and the same authoring process. The alternate route changes cone clipping
to polygon convex hulls, residual counting to explicit profile inventories, scalar backtracking order to
descending with exact 128-bit determinants, and adds an inline 6-ray bank (matched to the printed examples by
`family/witnesses.py`). The primary route has no bank.

Compiled outputs are regenerated in temporary directories and never assumed as input. An assertion failure,
overflow guard, sanitizer trap, or timeout never certifies an empty branch.

## Tested platforms, times and memory

Pure-Python stages were run from fresh folders whose paths contain spaces, including a fresh Git checkout, on
Windows (AMD64, Python 3.11.9) and Linux (Ubuntu 24.04 under WSL2, Python 3.12.16). The compiled stages were run on
Linux with `g++` 13.3.0, OpenMP and GMP C++. Measured on the author's machine:

| Command | Platform | Time | Peak memory |
| --- | --- | ---: | ---: |
| `reader.py native` | Windows, 1 core | 208 s | 180 MiB |
| `reader.py compiled --threads 4` | Linux | 501 s | 393 MB |
| `reader.py other --threads 4` | Linux | 335 s | 1,532 MB (allow at least 2 GiB) |

A second run on the same machine, from a clean copy of the candidate in a folder whose path contains spaces, gave

| Command | Platform | Time |
| --- | --- | ---: |
| `reader.py example` | Windows (Python 3.11.9) | under 1 s |
| `reader.py quick` | Windows (Python 3.11.9) | 8 s |
| `reader.py native` | Windows (Python 3.11.9) | 217 s |
| `reader.py damage` | Windows (Python 3.11.9) | 64 s |
| `reader.py example` | Linux (Python 3.12.16) | under 1 s |
| `reader.py quick` | Linux (Python 3.12.16) | 5 s |
| `reader.py native` | Linux (Python 3.12.16) | 146 s |
| `reader.py damage` | Linux (Python 3.12.16) | 44 s |
| `reader.py compiled --threads 4` | Linux (Python 3.12.16) | 546 s |
| `reader.py other --threads 4` | Linux (Python 3.12.16) | 361 s |

Timings depend on the machine and its other workloads. The mathematical results are deterministic.
