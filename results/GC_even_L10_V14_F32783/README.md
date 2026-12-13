# Two explicit even GC representatives: L10, V14, E23

Field: F_32783. The original two representatives from the completed multi-day
block-Wiedemann run are stored locally here, with a single shared oriented graph
basis. The large binary archives are excluded from Git; metadata, format
descriptions, and SHA-256 manifests remain tracked.

A fresh clone needs the binary files copied into this directory from a separate
archive. The self-contained representatives are `h0.lincomb.bin` and
`h1.lincomb.bin`. The shared-basis archive consists of `graphs.bin`,
`coefficients.bin`, and `automorphisms.bin`. Check these files against
`lincomb_manifest.json` and `manifest.json` when restoring them.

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

The manifest retains the original SHA-256 hashes for basis.tsv, vectors.tsv,
automorphisms.tsv, and metadata.txt. The standalone recovery tool has been
removed; the binary format specification above describes the stored data.
run.log.gz contains the original run log, including checkpoint resumptions.

## Direct LinComb / GC files

`h0.lincomb.bin` and `h1.lincomb.bin` store the original representatives directly
in the composable C++ LinComb format. Each is self-contained: a checked graph/field
header, a 64-bit term count, then ordered half-edge bytes and a 32-bit coefficient
per term. GC uses exactly the same format, without an additional header.

- h0: 1,703,907 nonzero terms; 85,195,626 bytes.
- h1: 1,703,920 nonzero terms; 85,196,276 bytes.

Zero coefficients are omitted. Graph labels, endpoint directions, edge order,
term order and residues are unchanged. These are h0 and h1, not the bracket and
its chosen complement. Each file was read through both LinComb and GC and every
term compared exactly. `lincomb_manifest.json` records SHA-256 hashes and source
archive identities. The original archive files remain intact.

```cpp
#include "graph.hpp"
#include "GC.hpp"

using Class = GC<14, 23, 0, 0, 0, 1>; // fieldType must be Z32783

gc_io::input in("results/GC_even_L10_V14_F32783/h0.lincomb.bin");
auto h0 = gc_io::deserialize<Class>(in);
// gc_io::deserialize<Class::L>(in) reads the same format from a fresh reader.
```

Format details: ../../IO/README.md, "Composable object serialization".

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
