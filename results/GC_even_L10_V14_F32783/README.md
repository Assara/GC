# Two explicit even GC representatives: L10, V14, E23

Field: F_32783. The original two representatives from the completed multi-day
block-Wiedemann run are stored here, with a single shared oriented graph basis.
No dependence on an ignored output/ folder or external graph enumeration remains.

- Basis dimension: 1,703,974 graphs.
- h0 support: 1,703,907 graphs.
- h1 support: 1,703,920 graphs.
- Both C_down*x and S_up*x were verified zero after automorphism conversion.
- The weighted Gram matrix is [[23251,18877],[18877,10824]] modulo 32783.
- Its determinant is 3814, certifying independence modulo boundaries.
- The rank estimate is 1,703,972. Completeness is probabilistic; the finite-field
  calculation does not establish a rational lift or completeness over Q.

The labels h0 and h1 refer to vector IDs 0 and 1 in coefficients.bin. They are
not intrinsically distinguished classes. Each first nonzero coefficient is 1.
Graphs preserve the vertex labels and ordered edge endpoints used by the solver.

See ../../GraphHomology/RepresentativeArchive.md for the binary format.

```bash
python3 tools/representative_archive.py verify results/GC_even_L10_V14_F32783
python3 tools/representative_archive.py unpack \
  results/GC_even_L10_V14_F32783 output/L10_recovered
```

The unpack command restores basis.tsv, vectors.tsv, automorphisms.tsv, and
metadata.txt, verifying their SHA-256 hashes against the original files.
run.log.gz contains the original run log, including checkpoint resumptions.

## Known bracket direction

With the conventions documented in bracket.json, the harmonic representative of
[L5,W9] has coordinates (29020,24612). Its orthogonal complement has coordinates
(12240,28421). Both are reconstructed by these linear combinations of h0,h1;
there is no need to store another pair of dense arrays. The complement is a
pairing-dependent choice, not an intrinsic identification of the other class.

The raw insertion bracket had support 569,888 and zero natural-splitting
residual. Its projection had support 1,703,927; the complement had 1,703,912.
Projection into the full common-kernel slice assumes the rank-based completeness
of our saved basis. We did not construct a splitting primitive for the difference.
