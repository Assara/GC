# Output-distance filtration, arity (1,1), no tadpoles

Connected hoQPois graphs, (c,d)=(0,1), with one labelled input and one
labelled output. All leg placements are included. Tadpoles are excluded
from every chain space. Equal directed parallel edges are sign-zero in
this parity; opposite directed edges remain allowed.

The computation covers degrees 0,-1,-2 at V=1,...,6. At degree q the
weight/loop number is W=V-q and E=W+V-1. Adjacent vertex layers are included
for both differential ranks, including V=7 when computing at V=6.

Let h(v) be undirected distance to the vertex carrying output 1. Use

    f(G) = sum_v (valence(v)/2 - 1) h(v).

Valence includes external legs. The vertex weights are positive and
additive under splitting. Splitting never decreases distances, so it
cannot decrease f. Contracting an edge between equal-height vertices
preserves all heights; conversely a split with unequal new heights
strictly increases f. Thus the filtration-preserving differential d0
retains exactly the lateral splits.

Reported dimensions are E1 = H(C,d0), not full hoQPois cohomology.
Matrices are split into independent blocks by f and by whether the two
legs lie on the same vertex. Both properties are preserved by d0.

| V | E1 degree 0 | E1 degree -1 | E1 degree -2 |
|---:|---:|---:|---:|
| 1-2 | 0 | 0 | 0 |
| 3 | 1 | 0 | 0 |
| 4 | 4 | 5 | 2 |
| 5 | 23 | 50 | 47 |
| 6 | 139 | 514 | 877 |

Same-vertex summands of those dimensions:

| V | E1 degree 0 | E1 degree -1 | E1 degree -2 |
|---:|---:|---:|---:|
| 1-3 | 0 | 0 | 0 |
| 4 | 1 | 2 | 1 |
| 5 | 4 | 10 | 14 |
| 6 | 22 | 95 | 168 |

Ranks use the existing checkpointed block Wiedemann solver over F32783,
one trial, seed 17, block width 16, eight workers. These are finite-field
probabilistic rank computations. Every adjacent d0 composition was
checked to vanish over the integers. The separate small regression checks
150 unsigned tadpole-free graphs and 921 raw splits: monotonicity,
lateral/equal-filtration equivalence, the filtration-jump-one formula,
descent through orientation relations, and integer d0 squared.

Small bases use the existing complete unsigned generator; tadpole and
sign-zero parents are retained only during enumeration. V=6,7 reuse the
existing saved graph files, then remove tadpoles and sign-zero graphs and
canonicalize with fixed leg labels. No large new enumeration is saved.
The eight weight runs took about 2.3 seconds together after compilation.

Reproduce from the repository root:

```sh
bash hqpGraphGeneration/run_distance_cohomology.sh
```

The runner skips completed weights; unfinished ranks resume their
checkpoints. `w*.tsv` contain the filtration blocks, `summary.tsv` the sums.

## The smallest higher-page example over Q

At W=5 the tadpole-free complex has only two nonzero chain groups:
dimension 7 at V=4 (degree -1) and dimension 25 at V=5 (degree 0).
Exact rational, filtration-preserving column reduction gives:

| Differential | Rank |
|---|---:|
| d0 on E0 | 2 |
| d1 on E1 | 2 |
| d2 on E2 | 3 |

Consequently degree -1 has dimensions 5,3,0 on E1,E2,E3, and degree 0
has dimensions 23,21,18. No later differential is possible in this case.
This rules out concentration after E1 or E2 even in positive arity.

`w5_full_differential.txt` stores this integer matrix: first the column
and row counts, then the row filtration values, then one line per column
containing its filtration followed by its coefficients. Both bases are
ordered by decreasing f, then by the canonical half-edge byte array.
`verify_small_pages.py` repeats the exact rational reduction on that file.

The two same-vertex degree -1 corollas in the regression test also give
nonzero rational cohomology of the quotient that discards leg-separating
splits. Their full differentials separate the legs, so this quotient
does not establish a counterexample for the full arity-(1,1) complex.
