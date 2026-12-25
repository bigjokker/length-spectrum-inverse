# Which lattices share a length spectrum? The Conway–Sloane family and the 105 pencil

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25635301.svg)](https://doi.org/10.5281/zenodo.25635301)

**bigjokker · Computer-assisted research preprint · Version 1.0.0 · 25 December 2026**

[Read the paper](paper.pdf) · [Check the results](VERIFY.md) · [TeX source](paper.tex) · [Licenses](LICENSE.md) · [Cite this edition](CITATION.cff)

Two lattices can have the same number of vectors of every length without being isometric. Conway and Sloane gave a
four-parameter family of such pairs in dimension four. For every member of that family, with arbitrary positive real
parameters, the paper determines all lattices with the same length counts. The paper answers the same
question for the 105 pencil. The length counts themselves force rank four. A rival lattice may have
irrational Gram entries and need not share a frame, a marking or a sublattice with the given lattice.

## The answer

| Lattice and parameters | Classes with its length counts |
| --- | --- |
| Conway–Sloane pair, weights with a repeated entry | 1 (the two members are isometric) |
| Conway–Sloane pair, four distinct weights, not on the six exceptional rays | 2 |
| Conway–Sloane pair on one of the six exceptional rays | 3 |
| 105 pencil, reduced slope in [−1, 7] other than −1, 1, 3, 5, 7 | 2 |
| 105 pencil, reduced slope −1, 1, 3, 5 or 7 | 1 (the two members are isometric) |

The six exceptional rays come in three rows. The two weight vectors of a row give four presentations with one length
spectrum and exactly three classes:

| Row | w | w′ |
| --- | --- | --- |
| I | (1, 10, 46, 115) | (2, 5, 23, 230) |
| II | (1, 22, 34, 187) | (2, 11, 17, 374) |
| III | (1, 28, 52, 91) | (4, 7, 13, 364) |

The paper also shows, assuming the published marked index-two classification, that if two distinct classes of a
rank-four length spectrum can be placed with an intersection of index two in both, then the graph of such placements
is a single edge or a path on three vertices, and the paths occur exactly for these three spectra.

## A check by hand

Take row II with the Gram matrices G/6 of the paper (Section 1.3). In each of the four presentations the vectors of
norm at most 70 form one antipodal pair at each of the norms 24, 40, 42, 48, 54 and 70. Because each of these norms
carries a single pair, the absolute inner product of the representatives of norms 40 and 42 is an invariant of the
lattice. It is 2 for one member and 6 for the other, so the two members are not isometric. Summing the squares of all
inner products of the six representatives gives 21808, 30500, 21808 and 21776 for the four presentations. Unequal
values prove that lattices are different. The equal pair is shown to be isometric by an explicit unimodular matrix in
Section 2 of the paper. `python -I -B reader.py example` repeats the calculation for all three rows.

## Why ties matter

In the original scale of the paper, set the weights to `(1, 3, 29, 103)`. Four patterns of absolute
coordinates attain the smallest positive squared length, 144. The patterns `(3,1,1,1)`, `(4,2,2,0)`,
`(6,6,0,0)` and `(12,0,0,0)` contribute 2, 2, 4 and 2 vectors, respectively. Keeping just the first
pattern would miss eight vectors. Section 5.2 derives the formula for all positive weights.

## Run the checks

Extract the archive, open a terminal (the package may sit in a path with spaces) and run, with Python 3.10 or later:

```sh
python -I -B integrity.py
python -I -B reader.py example
python -I -B reader.py quick
python -I -B reader.py native
python -I -B reader.py damage
```

On Linux with `g++` (C++17 and OpenMP) and, for the first command, the GMP C++ development files:

```sh
python -I -B reader.py compiled --threads 4
python -I -B reader.py other --threads 4
```

`python -I -B reader.py prereqs` reports which compiler parts are present. The Python stages need only the standard
library. The reader runs offline, writes nothing inside the folder and refuses to run with `-O`. A receipt can be written outside
the folder with `--json-out PATH`. If the compiled stages are skipped, `reader.py all --skip-compiled` returns
`INCOMPLETE` with exit code 3. [VERIFY.md](VERIFY.md) says what each stage proves or reproduces and lists the tested
platforms, times and memory; [expected_output.txt](expected_output.txt) gives the deterministic output.

## Mathematical dependencies

The paper separates hand proofs, finite computations that this package regenerates, and cited results: the
construction of Conway and Sloane ([Int. Math. Res. Notices 1992, no. 4, 93–96, Theorem 1](https://doi.org/10.1155/S1073792892000102)),
the non-isometry for four distinct weights by Cerviño and Hein ([Adv. Math. 228 (2011), Theorem 8](https://doi.org/10.1016/j.aim.2011.05.016)),
the equal-covolume ternary cutoff ([bigjokker, Sharp length cutoffs for ternary lattices, 1.0.0, Theorem 1(1)](https://doi.org/10.5281/zenodo.25620599),
with the bound due to Schiemann, [Math. Ann. 308 (1997), Theorem 4.5](https://doi.org/10.1007/s002080050086)) and
the [rank-four relative-index-two preprint](https://doi.org/10.5281/zenodo.24702442).
The 105 pencil uses its forward identity (Theorem 3.2) and parameter symmetries.
Only the placement graph needs its classification theorem (Theorem 1.1). Section 10 lists every dependency.

## How much has been checked?

Two C++ programs regenerate all seven closed regions in the proof. They share the mathematical reductions
and parts of their design. A separately written internal program checked all of region 7 and the local
decisions at the exceptional candidates in regions 1–6. The two C++ programs are included here. The internal
comparison is documented in the paper.

## Authorship, AI assistance and reuse

Please cite bigjokker, *Which lattices share a length spectrum? The Conway–Sloane family and the 105 pencil*,
version 1.0.0 (2026). The author used AI assistance in the research, proofs, programming, testing, writing and
internal review. This edition has no independent human referee report.

The [licenses](LICENSE.md) cover the programs under MIT and the paper, its source, the guides, the data and the
expected output under CC BY 4.0.
