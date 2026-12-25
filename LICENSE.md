# Licenses and provenance

Copyright © 2026 bigjokker for the original material in this package.

- **Programs and Git configuration** (`reader.py`, `integrity.py`, `reader_core/*.py`, `family/*.py`,
  `family/wide/*.h`, `family/wide/*.cpp`, `family/wide/*.py`, `family/second/*.h`, `family/second/*.cpp`,
  `family/second/*.py`, `height/*.py`, `middlemix/*.py`, `pencil/*.py`, `.gitattributes`, `.gitignore`):
  MIT License, see [LICENSES/MIT.txt](LICENSES/MIT.txt).
- **Documentation, data, and verification artifacts** (`README.md`, `VERIFY.md`, `LICENSE.md`, `CITATION.cff`,
  `SHA256SUMS`, `family/*.json`, `family/second/*.json`, `family/wide/*.tsv.gz`, `height/*.json`,
  `middlemix/*.json`, `pencil/*.json`, `expected_output.txt`, `paper.tex` and `paper.pdf`):
  Creative Commons Attribution 4.0 International, see [LICENSES/CC-BY-4.0.txt](LICENSES/CC-BY-4.0.txt).

## Dependencies and external works

- Pure-Python stages (`identity`, `example`, `quick`, `native`, `damage`, `prereqs`) use only the Python 3.10+
  standard library. No third-party Python package is required or bundled.
- Compiled stages (`compiled`, `other`) invoke the reader's system toolchain (not bundled): `g++` with C++17 and
  OpenMP (`-fopenmp`), plus for `compiled` only, the GMP C++ development headers and libraries (`gmpxx.h`,
  `-lgmpxx`, `-lgmp`, LGPL-3.0+/GPL-2.0+ system library linked dynamically at run time; not distributed here).
- No third-party paper, licensed archive, correspondence, binary, or private note is included. Cited published
  works (Conway and Sloane 1992; Cerviño and Hein 2011; Schiemann 1997; and the author's preprints with DOIs
  `10.5281/zenodo.24702442`, `10.5281/zenodo.25620599` and `10.5281/zenodo.25627437`) are referenced only.

## AI assistance and review status

The author used AI assistance in the research, proofs, programming, testing, writing, and internal review of
all material in this package. This edition has no independent human referee report.
