# Connected hoQPois cohomology over F32783

Tadpoles and parallel edges are included in generation. Orientation-reversing
automorphisms give zero basis elements. Hairs, when present, are labeled.
Only vertex-containing connected graphs are included.

## Requested case: no hairs, V=4, E=11

Convention `(c,d)=(0,1)`, loop order 8, weight 7, cohomological degree -3.

| V | E | Unsigned graphs | Signed basis dimension |
|---|---|---|---|
| 3 | 10 | 95 | 0 |
| 4 | 11 | 548 | 7 |
| 5 | 12 | 1765 | 152 |

Incoming rank 0, outgoing rank 7 (97 nonzero entries), cohomology dimension **0**.
All seven middle-layer basis graphs contain tadpoles.
The signed middle basis was also checked by independent exhaustive directed
adjacency enumeration, including diagonal entries.

The integer differential satisfies d²=0. Ranks use deterministic sparse
elimination over F32783. A full-column-rank minor modulo this prime is also
nonzero over Q, so the zero cohomology result here holds over Q as well.

Reproduce from the repository root:

```sh
make -C hqpGraphGeneration cohomology-case LOOP=8 V=4
build/hqp_cohomology_L8_V4 > results/hqp_cohomology_F32783/L8_V4.tsv \
    2> results/hqp_cohomology_F32783/L8_V4.log
```

## No hairs, V=4, E=9

Convention `(c,d)=(0,1)`, loop order 6, weight 5, degree -1.

| V | E | Unsigned graphs | Signed basis dimension |
|---|---|---|---|
| 3 | 8 | 26 | 1 |
| 4 | 9 | 55 | 9 |
| 5 | 10 | 50 | 13 |

Incoming rank 1, outgoing rank 2, kernel dimension 7, cohomology dimension **6**
over F32783. Eight of the nine middle-layer basis graphs contain tadpoles.
The outgoing matrix has five nonzero entries. Integer d²=0 was verified.
Data and logs: `L6_V4.tsv`, `L6_V4.log`.

The graph `(0,0),(0,1),(0,2),(1,0),(1,1),(2,2),(2,3),(3,0),(3,3)`
is a nonzero cycle and is not a boundary: appending its coordinate column
to the incoming differential increases rank from 1 to 2 over F32783.

```sh
make -C hqpGraphGeneration cohomology-case LOOP=6 V=4
build/hqp_cohomology_L6_V4
```

## Initial survey

The fixed-four-vertex survey at 18 total half-edges is in
`arities_T9_V4.tsv`, with progress and adjacent dimensions in
`arities_T9_V4.log`. It uses `(c,d)=(0,1)` and labeled hairs, including
tadpoles. There are 0 through 6 input/output pairs; `E=9-IO`, loop order
`6-IO`, weight 5, and degree -1 in every row. The adjacent layers have
3 vertices/16 half-edges and 5 vertices/20 half-edges.

| IO pairs | E | Loop | Chain dimension | Incoming rank | Outgoing rank | Cohomology |
|---|---|---|---|---|---|---|
| 0 | 9 | 6 | 9 | 1 | 2 | 6 |
| 1 | 8 | 5 | 93 | 6 | 87 | 0 |
| 2 | 7 | 4 | 921 | 90 | 831 | 0 |
| 3 | 6 | 3 | 7137 | 838 | 6299 | 0 |
| 4 | 5 | 2 | 41604 | 5185 | 36419 | 0 |
| 5 | 4 | 1 | 164100 | 19666 | 144434 | 0 |
| 6 | 3 | 0 | 327600 | 34321 | 293279 | 0 |

Every integer matrix composition vanishes. The positive-IO vanishing results
also hold over Q: finite-field ranks already sum to the middle dimension,
so neither rank can increase over Q. Exact rational elimination confirms
the hairless ranks and explicit cycles too; see `L6_V4_cycles/README.md`
and `L6_V4_cycles/cycles_and_boundary.pdf`. The final tree case took 534 seconds.

```sh
make -C hqpGraphGeneration cohomology-arities TOTAL=9 V=4
build/hqp_cohomology_arities_T9_V4 > results/hqp_cohomology_F32783/arities_T9_V4.tsv \
    2> results/hqp_cohomology_F32783/arities_T9_V4.log
```

`hqp_cohomology.tsv` records all weights 1 through 3 in both conventions
`(c,d)=(0,0)` and `(0,1)`, with all possible hair counts and vertex counts.
Weight is `w=IO+E-V`; degree is `V-(c+d)*w`.

For `(0,1)`, all cohomology in this survey has excess `w-V=0`, hence has
4-valent representatives. For `(0,0)`, the hairless one-vertex graphs at
weights 2 and 3 each give an additional one-dimensional cohomology group.
These are finite calculations, not a general concentration result.

Validation includes integer d²=0, zero differential on sign-zero
presentations, and orientation equivariance tests for vertex and edge swaps.
