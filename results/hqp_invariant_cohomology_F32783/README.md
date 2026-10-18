# Cohomology of disconnected hair-invariant hqp graphs

Field F32783, (c,d)=(0,1). Ordinary independent input/output hair permutations.
All disconnected graphs, tadpoles and parallel edges are included. Each hair pair counts one input and one output.
Weight W=IO+E−V is preserved by splitting; degree=V−W.
Exact sparse ranks over the stated field. Sign-zero descent and d²=0 checked over integers.
Generation, matrix construction and independent arity rank jobs use eight workers.

## Degree zero

| Hair pairs | W=4, V=4 | W=5, V=5 | W=6, V=6 |
|---:|---:|---:|---:|
| 0 | 8 | 12 | 72 |
| 1 | 24 | 105 | 492 |
| 2 | 45 | 304 | 1584 |
| 3 | 52 | 337 | 2475 |
| 4 | 32 | 210 | 2096 |
| 5 | 9 | 98 | 1030 |
| 6 | 1 | 36 | 341 |
| 7 | 1 | 9 | 107 |
| 8 | 1 | 1 | 36 |
| 9 | — | 1 | 9 |
| 10 | — | 1 | 1 |
| 11 | — | — | 1 |
| 12 | — | — | 1 |

## Nonzero negative-degree groups

| W | V | Degree | Hair pairs | Edges | Dimension |
|---:|---:|---:|---:|---:|---:|
| 5 | 4 | -1 | 0 | 9 | 6 |
| 6 | 5 | -1 | 0 | 11 | 10 |
| 6 | 5 | -1 | 1 | 10 | 6 |
| 6 | 5 | -1 | 2 | 9 | 6 |

All other completed negative-degree entries in the TSV files vanish.

This covers degrees 0, −1, −2 at V=4; degrees 0, −1 at V=5; and degree 0 at V=6.
V=5 degree −2 and V=6 degrees −1, −2 require weights 7–8 and are not computed here.
Logs, exact chain dimensions and adjacent ranks are in w4.tsv, w5.tsv, w6.tsv and the corresponding .log files.
