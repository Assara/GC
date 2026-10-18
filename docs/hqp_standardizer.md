# hqpGraph standardizer

`hqpGraph<IO,E,V,c,d,Field>::canonized(basis)` calls
`hqpGraphStandardizer<Graph>::standardize4(basis)` and integrates with
`LinComb::standardize_all()` / `standardize_and_sort()`.

The first `2*IO` entries are labeled hairs, alternating incoming/outgoing.
The remaining entries are directed internal edges `(target,source)`.
Hair positions stay fixed; vertices and internal edges may be permuted.
Self-loops and parallel edges are allowed.

The baseline follows `Graph::standardize4`: color refinement, branching in
the first unresolved vertex group, pruning by refinement certificates, and
comparison of surviving fully labeled graphs. Each vertex has a pair of 64-bit
signatures: incoming and outgoing. Refinement compares the pair lexicographically;
neighbor contributions use both halves but accumulate into separate directions.
Neighbor hashes are computed once per vertex per refinement. Hashes guide refinement; final equality
is checked on the actual half-edge arrays.

Signs follow the existing Graph orientation convention:

- Edge transposition: `(-1)^(c+d)`.
- Vertex transposition: `(-1)^(c+d+1)`.
- No edge reversal or hair permutation is performed.

The coefficient becomes zero for a sign-reversing automorphism, including
parallel identical directed edges when edge transpositions have sign -1.
The stored graph of a zero term is unspecified. This is graph canonicalization,
not reduction modulo QPois relations. Raw splitting still supplies no additional
differential signs.

## Independent input/output hair permutations

`Graph::canonized_hair_invariant(basis)` uses
`hqpGraphStandardizer<Graph, true>::standardize4(basis)`.
The same standardizer's `standardize_no_sign(graph)` supplies unsigned keys.
The default standardizer and `Graph::canonized` retain labeled hairs.

This mode takes ordinary coinvariants under `S_IO x S_IO`: input and output
labels permute independently, with no sign from hair relabeling. It does not
implement a sign-twisted action on the external labels. Existing vertex and
internal-edge signs still apply, including newly exposed negative automorphisms.

Initial refinement uses input/output hair counts rather than label identities.
For each surviving vertex labeling, incoming attachments and outgoing
attachments are sorted separately. Thus hair permutations need no factorial
search. Tadpoles and parallel edges use the existing rules.

This is a representative of a coinvariant class, not an expanded invariant
orbit sum. Identifying coinvariants with invariants by averaging requires the
group order to be invertible in the coefficient field. Existing LinComb
normalization still uses labeled canonicalization; callers of this mode must
canonicalize each term with `canonized_hair_invariant` before collecting terms.
The cohomology survey has not been switched to this quotient.

Tests compare this mode with exhaustive vertex and independent hair
permutations, for all four c/d parities, including a symmetry exposed only
when hair labels are forgotten.

## Checks and performance comparisons

Run from the repository root:

```sh
make test-hqp hqp-standardizer-perf
build/hqp_standardizer_perf 1000 3 17 > output/hqp_standardizer_new.tsv
```

Arguments are graphs per case, timed iterations, and random seed. Generation
and warmup are outside timing. The benchmark is single-threaded and covers
random balanced graphs with and without parallel edges, labeled hairs, symmetric graphs, and raw split outputs
in both edge-sign parities. Timings include result checksums; zero counts are
reported separately to expose fast zero detection. Checksums must agree for
optimizations preserving the canonical ordering. Changing that ordering can
change checksums, so use the correctness tests to compare those variants.

`make test-hqp` checks splitting against exhaustive assignments and
standardization against exhaustive signed orbits on small graphs, random
relabelings, idempotence, and LinComb integration, for all four c/d parities.

The initial timing sample is `output/hqp_standardizer_baseline.tsv`;
`build/hqp_standardizer_perf_baseline` preserves its executable. For useful
comparisons run both binaries on the same idle machine with the same arguments.

## Separate-signature comparison

Compared the saved combined-signature executable with the paired-signature
implementation using 10,000 graphs per case, five timed iterations, seed 17,
and two runs in opposite executable order. Median microseconds per graph:

| Case | (c,d) | Combined | Separate |
| --- | --- | ---: | ---: |
| Random V12 | (0,0) | 3.939 | 3.617 |
| Random V12 | (0,1) | 4.179 | 3.847 |
| Symmetric V12 | (0,0) | 11.438 | 10.615 |
| Symmetric V12 | (0,1) | 11.429 | 10.528 |
| Split V7 | (0,0) | 0.573 | 0.537 |
| Split V7 | (0,1) | 0.735 | 0.702 |

All twelve cases improved in this measurement, with throughput ratios of
1.043–1.089. This measures both paired signatures and per-vertex hash reuse;
it does not isolate their individual effects. The color storage doubles from
8 to 16 bytes per vertex per attempt. Canonical labeling order changes.
Zero counts agree between implementations; exhaustive signed-orbit tests and
address/undefined-behavior sanitizer checks passed for the new version.
Raw measurements: `output/hqp_{combined,separate}_comparison_{1,2}.tsv`.
