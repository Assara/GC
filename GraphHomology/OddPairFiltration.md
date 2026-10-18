# Odd-valence filtration

Let `p(G)` be half the number of odd-valent vertices. The handshaking lemma
makes it an integer. Contracting an edge joining degrees `a,b` produces degree
`a+b-2`. Hence contraction preserves p unless both endpoints are odd, in which
case p decreases by one. The increasing filtration by `p <= k` is preserved.

Write `d = d0 + d1`, where d0 preserves p and d1 lowers it. Our first page means
`E1 = H(C,d0)`, not the associated graded chain space E0. At each loop L,
vertex number V, and p, its dimension is

    dim E1(L,V,p) = dim C(L,V,p) - rank d0(L,V,p) - rank d0(L,V+1,p).

## The conjecture tested

Every odd-valent vertex has degree at least 3; every even-valent vertex has
degree at least 4. Thus `2E >= 3(2p)+4(V-2p) = 4V-2p`. Substituting
`E=L+V-1` gives `V <= L-1+p`. Equality holds if and only if all degrees are
3 or 4. In particular, the entire chain group on this boundary consists of
3–4-valent graphs, and there are no such graphs below it at fixed L,p.

The conjecture is therefore exactly the vanishing of E1 for `V < L-1+p`.
There is no need to choose homology representatives to test this statement.
An off-boundary nonzero dimension is a counterexample in the computed field
and graph model; probabilistic rank estimates need confirmation before being
treated as counterexamples.

If the conjecture holds at a fixed L, no higher differential beyond d1 can
survive: dr changes `(V,p)` to `(V-1,p-r)`, which for r>1 lies above the
allowed boundary when the source lies on it. The spectral sequence then
collapses at E2. Moreover, E1 on the boundary is a kernel with no incoming d0
boundaries. Its representatives are actual d0-cycles supported on 3–4-valent
graphs; d1 there contracts 3–3 edges to 4-valent vertices.

## Computation

`tools/build_odd_pair_complex.cpp` uses the existing enumeration and contraction
matrix construction. It separates the p-preserving terms, assigns local basis
indices, and checks every adjacent product `d0*d0=0` over the integers. It also
checks the valence/equality characterization above on every basis graph.
Only adjacent bases and differential blocks need to remain in memory.

`tools/odd_pair_homology.cpp` removes isolated rows/columns and pivots alone in
their row or column. These pivots require no fill-in and contribute exactly
one to rank. Block Wiedemann computes the remaining rank over F32783, using
block width 16, eight threads, seed 17, one trial, random diagonal
preconditioning, recurrence validation, and periodic checkpoints. The smaller
matrix dimension is used for Krylov generation. No nullspace is reconstructed.
Matrices/cores of at most 2000 rows and columns are independently checked by
exact sparse elimination. The table's `ranks_exact` flag records when both
ranks were determined exactly, either by peeling alone or by that check.

Each differential uses the shared matrix serializer, preceded by a header
recording L,V,p,parity and field. Completed ranks use the checkpoint serializer
and include a checksum of their matrix file. Partial Krylov/recurrence state
is resumable. `homology.tsv` is updated after each completed rank; a row appears
only when both adjacent ranks are available.

The graph model is the existing **simple, cut-vertex-free, at least trivalent**
complex, with contractions producing parallel edges discarded for both parity
conventions. These first-page results do not establish the same assertion for
a larger filtered complex: an unfiltered quasi-isomorphism alone does not
identify first pages. Loops 1 and 2 have no graphs in this simple graph model.

Run from the repository root:

```sh
bash tools/run_odd_pair_filtration.sh \
  output/odd_pair_filtration_L10_20260925 \
  output/L10_V14_krylov_sample_nhhnUm/seeds
python3 tools/summarize_odd_pair_filtration.py \
  output/odd_pair_filtration_L10_20260925 \
  results/odd_pair_filtration_F32783
```

The script processes loops 3 through 10 and both parities. It builds with
`-O3 -march=native`, leaves live build/rank logs under each `L*_even/odd`
directory, and reuses completed matrices and ranks when restarted.

For the 2026-09-25 run, `update_report.py` in the run directory refreshes the
combined table while the computation proceeds. `continue_L11.py` measures the
whole L10 stage from completion of L9 through completion of both L10 parities.
It starts L11 only if that elapsed time is less than 3600 seconds, as requested;
otherwise it records the decision and leaves the L10 computation running.

Validation: 500 randomized sparse matrices gave identical exact ranks before
and after pivot removal. Resuming an L8 recurrence checkpoint and reusing its
other completed ranks reproduced its rank record and homology table byte for
byte. The graph-run checks and small-matrix rank comparisons above are also
performed during computation.
