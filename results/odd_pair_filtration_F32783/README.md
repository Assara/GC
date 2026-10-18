# Odd-valence-pair filtration: first-page dimensions

Field: F32783. Both graph-complex parity conventions. Simple, cut-vertex-free,
at least trivalent graphs; parallel-edge contraction targets are discarded.

Here p is half the number of odd-valent vertices; E1 is homology of the
p-preserving contraction differential. The conjectured support is V=L-1+p,
which is exactly the locus of 3–4-valent graphs.

Completed loop/parity cases: 14/16. Off-locus nonzero entries: 0.

Tables give total E1 dimension at each p, summed over V. A dash means
p is outside the possible range. Only fully computed cases appear.

## Even parity

| L | p=0 | p=1 | p=2 | p=3 | p=4 | p=5 | p=6 | p=7 | p=8 | p=9 | Ranks |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 0 | 0 | 1 | — | — | — | — | — | — | — | exact |
| 4 | 0 | 0 | 0 | 0 | — | — | — | — | — | — | exact |
| 5 | 0 | 0 | 1 | 0 | 0 | — | — | — | — | — | exact |
| 6 | 0 | 0 | 2 | 8 | 12 | 7 | — | — | — | — | exact |
| 7 | 0 | 2 | 22 | 66 | 101 | 83 | 29 | — | — | — | exact |
| 8 | 1 | 7 | 92 | 506 | 1249 | 1527 | 909 | 211 | — | — | some probabilistic |
| 9 | 0 | 40 | 661 | 4047 | 12726 | 22397 | 22210 | 11595 | 2482 | — | some probabilistic |

## Odd parity

| L | p=0 | p=1 | p=2 | p=3 | p=4 | p=5 | p=6 | p=7 | p=8 | p=9 | Ranks |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 0 | 0 | 1 | — | — | — | — | — | — | — | exact |
| 4 | 0 | 0 | 0 | 1 | — | — | — | — | — | — | exact |
| 5 | 0 | 0 | 0 | 2 | 4 | — | — | — | — | — | exact |
| 6 | 1 | 1 | 1 | 3 | 13 | 12 | — | — | — | — | exact |
| 7 | 0 | 4 | 22 | 49 | 82 | 107 | 58 | — | — | — | exact |
| 8 | 0 | 7 | 134 | 555 | 1120 | 1375 | 1028 | 347 | — | — | some probabilistic |
| 9 | 0 | 22 | 642 | 4315 | 13146 | 21965 | 21543 | 11997 | 2970 | — | some probabilistic |

## Interpretation

Every computed nonzero entry lies at V=L-1+p. The computed range supports
the conjecture over this field and in this graph model; it is not a
proof for all loops, characteristic zero, or a larger filtered complex.

`dimensions.tsv` includes individual bidegrees, both differential ranks,
zeros, and exactness flags. `nonzero.tsv` contains only nonzero entries.

Method: exact degree-one pivot removal followed by Block Wiedemann on
the remaining core (width 16, seed 17, one trial, eight threads). Small
cores are checked by exact elimination. All adjacent d0 products are
checked over the integers. No homology vectors were reconstructed.

Run data and live logs: `output/odd_pair_filtration_L10_20260925`.

See `GraphHomology/OddPairFiltration.md` for definitions and reproduction.
