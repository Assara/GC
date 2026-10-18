# hoQPois: degrees 0, -1, -2, weights 1–5

Connected graphs, labeled input/output hairs, tadpoles and parallel edges included.
Convention (c,d)=(0,1); field F32783. Weight w=IO+E-V; degree=V-w; loop=w+1-IO.
Each vertex has at least two inputs and two outputs. Vertex-free and disconnected graphs are excluded.

Graphs are generated as trees, then the last input/output pair is glued repeatedly.
Degree -3 is included where needed to compute boundaries in degree -2.
All computed consecutive differentials compose to zero over the integers.

| Weight | IO pairs | Loop | H⁰ | H⁻¹ | H⁻² |
|---|---|---|---|---|---|
| 1 | 0 | 2 | 0 | 0 | 0 |
| 1 | 1 | 1 | 1 | 0 | 0 |
| 1 | 2 | 0 | 1 | 0 | 0 |
| 2 | 0 | 3 | 1 | 0 | 0 |
| 2 | 1 | 2 | 2 | 0 | 0 |
| 2 | 2 | 1 | 5 | 0 | 0 |
| 2 | 3 | 0 | 8 | 0 | 0 |
| 3 | 0 | 4 | 1 | 0 | 0 |
| 3 | 1 | 3 | 6 | 0 | 0 |
| 3 | 2 | 2 | 26 | 0 | 0 |
| 3 | 3 | 1 | 88 | 0 | 0 |
| 3 | 4 | 0 | 169 | 0 | 0 |
| 4 | 0 | 5 | 7 | 0 | 0 |
| 4 | 1 | 4 | 21 | 0 | 0 |
| 4 | 2 | 3 | 139 | 0 | 0 |
| 4 | 3 | 2 | 769 | 0 | 0 |
| 4 | 4 | 1 | 3086 | 0 | 0 |
| 4 | 5 | 0 | 6799 | 0 | 0 |
| 5 | 0 | 6 | 11 | 6 | 0 |
| 5 | 1 | 5 | 89 | 0 | 0 |
| 5 | 2 | 4 | 809 | 0 | 0 |
| 5 | 3 | 3 | 6319 | 0 | 0 |
| 5 | 4 | 2 | 39847 | 0 | 0 |
| 5 | 5 | 1 | 180646 | 0 | 0 |
| 5 | 6 | 0 | 443821 | 0 | 0 |

Weights 1–2 reuse the original tree-and-gluing survey. Weight 3 was rerun and matched all saved rows.
Weights 4–5 use the single-weight tree-and-gluing survey mode.
The degree -1 differential ranks at weight 5 are also recorded in ../arities_T9_V4.tsv.
The independent weight-5 rank rerun completed and reproduced the previous degree -1 results.

Reproduce a full weight (including the required incoming boundaries):

```sh
make -C hqpGraphGeneration cohomology-survey WEIGHT=5
build/hqp_cohomology_tree_gluing_w5
```

Degree 0: all vertices 4-valent. Degree -1: one 6-valent vertex.
Degree -2: two 6-valent vertices or one 8-valent vertex; all other vertices 4-valent.
