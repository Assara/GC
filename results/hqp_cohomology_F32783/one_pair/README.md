# One input/output pair: vertices 5–8

(c,d)=(0,1), F32783, connected balanced directed graphs, tadpoles and parallel edges included.
The single input and output are labeled. All vertices have at least two inputs and two outputs.
Weight equals loop order; degree=V-weight. Degree 0 is 4-regular; degree -1 has one
6-valent vertex; degree -2 has two 6-valent vertices or one 8-valent vertex.

| Vertices | H⁰ | H⁻¹ | H⁻² |
|---|---|---|---|
| 5 | 89 | 0 | 0 |
| 6 | 437 | 0 | 0 |
| 7 | 2448 | pending | pending |
| 8 | pending | pending | pending |

Computed ranks use deterministic sparse elimination. Each consecutive differential
composition is verified over the integers. A pending entry is not a zero.

Fixed-arity generation starts from the tadpole seed. Unsigned graphs are deduplicated
with linear_probe_set, including sign-zero parents. The generator uses progress callbacks;
text output uses IO/Text.hpp and fwrite. No ostream parameter or file stream is used.

Weights 5–10 provide the requested entries. LAST_VERTEX=8 includes vertex 9 where
necessary to compute outgoing differentials. Each differential is ranked once per weight.
The batch was launched with a 10 GiB virtual-memory limit; a resource failure stops the batch.

Reproduce one weight:

```sh
make -C hqpGraphGeneration cohomology-fixed-arity IO=1 WEIGHT=8 LAST_VERTEX=8
build/hqp_cohomology_IO1_w8_Vmax8 > weight_8.tsv 2> weight_8.log
```
