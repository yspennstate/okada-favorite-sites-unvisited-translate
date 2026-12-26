# Favorite sites with forbidden translates for planar simple random walk

Zenodo: [doi:10.5281/zenodo.24907636](https://doi.org/10.5281/zenodo.24907636) (all versions).

Yitzchak Shmalo

For simple random walk on Z^2 and a finite set H of forbidden offsets, M_H(n) is the largest local time at time n among visited sites x whose translate x + H is unvisited. The paper answers Okada's first open problem in dimension two and his second in its deterministic-time form. For fixed or subpolynomial admissible patterns, M_{H_n}(n)/(b_{H_n} log n) tends to 1 almost surely, with b_H = 1/(-log P_0(T_0^+ < T_H)). For offsets in the annulus (n^beta, 2n^beta] with 0 < beta < 1/2, it proves the upper bound 4 beta (1 - beta)/pi (in probability and almost surely along dyadic times), the sharp uniform lower bound 2 beta/pi, the exact value 1/pi when the offsets grow at least like n^(1/2), and that the normalized maximum need not converge.

`main.tex` and [`main.pdf`](main.pdf) are the paper. None of the computations below is used in the proofs; they are the finite-size checks of Section 6.

## Computations

| program | output | Section 6 |
|---|---|---|
| `code/green.py`, `code/check_annular_green.py` | `expected/green.txt`, `expected/check_annular_green.txt` | disc Green values and the remainder range (open disc, i^2 + j^2 < R^2) |
| `code/finite_clock.py`, `code/check_discovery.py` | `expected/finite_clock.tsv`, `expected/check_discovery.txt` | exact path counts: all 4^8 walks, 12 comparisons, and the n = 256 expected counts |
| `code/square_jumps.cpp` | `expected/square_jumps.tsv` | square-exit simulations of Table 1 |
| `code/spectral.py` (and `--endpoints`) | `expected/spectral.tsv`, `expected/endpoints.tsv` | exact spectral predictions of Table 1 |
| `code/killed_walk.cpp batches N`, then `code/compare.py <folder>` | `expected/paths.tsv`, `expected/comparison.tsv` | fixed-design path replicates against the Green predictions |

Python 3 (standard library) and a C++17 compiler are the only requirements. The C++ programs use fixed seeds; `square_jumps.cpp` takes about an hour on one core.

## License

The paper (main.tex, main.pdf) is licensed under CC BY 4.0. The code in `code/` and the files in `expected/` are licensed under the MIT License; see LICENSE.
