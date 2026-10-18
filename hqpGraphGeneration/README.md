# hqpGraph generation

## Cohomology

For one fixed hair arity, generate from its tadpole seed and compute each
differential only once:

```sh
make -C hqpGraphGeneration cohomology-fixed-arity IO=1 WEIGHT=6 LAST_VERTEX=8
build/hqp_cohomology_IO1_w6_Vmax8
```

With one input/output pair, weight equals loop order. Weights 5–10 cover
degrees 0, -1, -2 at vertices 5–8. The calculation includes the next vertex
layer when needed for the outgoing differential. Completed bases and matrices
are released as the vertex number advances. Generation deduplicates with
`linear_probe_set`, retaining unsigned graphs even if their signed class is zero.
Progress is a generator callback; the executable formats text through
`IO/Text.hpp` and writes it using `fwrite`.

To compute a complete weight in convention `(c,d)=(0,1)`, generating trees
first and then gluing the last input/output pair repeatedly:

```sh
make -C hqpGraphGeneration cohomology-survey WEIGHT=4
build/hqp_cohomology_tree_gluing_w4
```

The cohomological degree is `V-w`. Degree 0 is 4-regular; degree -1 has
one 6-valent vertex; degree -2 has two 6-valent vertices or one 8-valent
vertex, with all remaining vertices 4-valent. Computing degree -2 requires
the incoming differential from degree -3. This mode computes all layers
of the chosen weight, so those boundaries are included automatically.

```sh
make -C hqpGraphGeneration run-cohomology WEIGHT=3
```

Computes connected, labeled-hair cohomology over F32783 for both `(c,d)=(0,0)`
and `(0,1)`, including tadpoles and parallel edges. Weight is
`w = IO + E - V = IO + loop - 1`; splitting preserves weight and IO.
All vertex layers `1 <= V <= w` are included. Degree is `V-(c+d)*w`;
excess `w-V` is zero precisely for graphs with only 4-valent vertices.
Vertex-free components and disconnected graphs are outside this calculation.

The TSV gives chain dimensions, incoming/outgoing ranks and cohomology
dimensions. Ranks use deterministic sparse elimination. Every consecutive
pair of differential matrices is checked to compose to zero over the integers;
sign-zero graph presentations are checked to have zero differential.
Initial results are in `results/hqp_cohomology_F32783/`.

For a single hairless case with `(c,d)=(0,1)`:

```sh
make -C hqpGraphGeneration cohomology-case LOOP=8 V=4
build/hqp_cohomology_L8_V4
```

This uses `LoopGenerator.hpp`: start with one vertex and `LOOP` tadpoles,
then split and deduplicate unsigned graphs through the required vertex layers.
Every connected graph has a spanning tree; contracting it produces this seed,
which proves completeness. Keeping sign-zero parents is essential.

For all connected arities at a fixed vertex count and total half-edge count:

```sh
make -C hqpGraphGeneration cohomology-arities TOTAL=9 V=4
build/hqp_cohomology_arities_T9_V4
```

`TOTAL` is half the number of half-edges, including hairs. This example computes
18 half-edges at four vertices, with `IO=0,...,6`, in convention `(0,1)`.
Hairs remain individually labeled. Each arity is generated and solved separately;
adjacent layers have `V-1, TOTAL-1` and `V+1, TOTAL+1` so the differential
preserves weight and hair count. Progress goes to stderr; each completed arity
is flushed to the TSV output immediately.

## Fixed vertices and total half-edges

```sh
make -C hqpGraphGeneration run-dimensions V=3 TOTAL=6
```

`TOTAL = N_IO + N_EDGES`; there are `2*TOTAL` half-edges. Generate trees
at the requested vertex count, then reduce IO by one and increase E by one
until no hairs remain. The last incoming/outgoing hair pair becomes the first
internal edge by constructing the new graph type from the unchanged array.
Canonicalize without signs and deduplicate after every conversion.

One fixed hair pair suffices because each layer contains every labeled-hair
graph: any non-tree edge of a target can be cut and assigned the last hair
labels to obtain a parent. Always retain sign-zero graphs as parents.

The report includes unsigned graph counts and signed basis dimensions for
(c,d)=(0,0) and (0,1), with labeled hairs. These are chain-space dimensions,
not homology dimensions. `TOTAL >= 2*V` is necessary for minimum valence four.
The tests compare all layers at V=2,3 and TOTAL=2*V against direct enumeration
of hair attachments and directed adjacency matrices, independent of gluing.

## Trees

```sh
make -C hqpGraphGeneration run-trees IO=4
build/hqp_trees_4 --list
```

Generates every connected balanced directed tree with `IO` labeled incoming
and `IO` labeled outgoing hairs and minimum vertex valence four. Starts with
the single corolla and splits through all layers `1 <= V <= IO-1`, with
`E=V-1`. Reports raw split counts, unique tree counts and time for each layer.
`--list` also prints the hairs and directed edges of every tree. Sign-zero
trees are retained. Hair labels remain fixed; the invariant-hair choice is open.

`TreeGenerator.hpp` exposes `hqp_generation::generate_trees<IO>(visitor)`.
The visitor receives `(const std::vector<Graph>& layer, std::size_t raw_splits)`
for each vertex count; use a generic lambda because the graph type changes.
The optional template arguments `c,d,Field` follow the graph conventions;
a following `StopVertices` argument stops splitting at a selected layer.
For IO less than two there are no allowed vertex-containing trees.

Completeness follows by contracting a tree edge: balanced vertices of arities
a,b merge to a balanced vertex of arity a+b-1 >= 3. Repeating reaches the seed;
reversing gives allowed splits. Splitting preserves the underlying tree.
The tests compare all generated layers through IO=4 against independent
enumeration of tree edges, their directions, and all labeled hair attachments.

## First trial: split a vertex with tadpoles and hairs

From the repository root:

```sh
make -C hqpGraphGeneration run IO=2 TADPOLES=2
make -C hqpGraphGeneration test
```

The seed has one vertex, `TADPOLES` directed self-loops, and `IO` incoming
and `IO` outgoing labeled hairs. The existing raw splitting method generates
all balanced splits into two vertices, each at least 4-valent. The trial
canonicalizes without signs, then sorts and deduplicates. It reports raw and
unique counts, timings, and every distinct resulting graph. Hair labels are
kept for this trial; no invariant-hair quotient is imposed.

Sign-zero graphs remain in the generation set. The tests compare the generated
sets against independent enumeration of all connected two-vertex balanced
directed multigraphs with the specified hairs and edge count.

This is the unoptimized baseline: raw splits are materialized as a LinComb,
and canonical graphs are collected in a vector before deduplication.

## Disconnected corollas with unlabeled hairs

```sh
make -C hqpGraphGeneration disconnected V=3 TOTAL=6
build/hqp_disconnected_V3_T6
make -C hqpGraphGeneration test-disconnected
```

`DisconnectedGenerator.hpp::generate_disconnected<V,Total>(visit, threads=8)`
starts at E=0 with all partitions of Total into V balanced corolla arities,
each at least two. At each step it connects every available input/output
endpoint pair, canonicalizes under independent hair permutations, and
removes duplicates. Hairs attached to the same vertex are interchangeable,
so each endpoint-vertex pair is processed once. This is enumeration, not a
linear gluing operator: no hair-choice multiplicities are attached.

All components, tadpoles, parallel edges and unsigned sign-zero parents are
retained. Cutting all internal edges of any balanced graph produces one of
the seeds, so the layers cover all such graphs with these V and Total.
There is no connectedness filter. The callback receives sorted unsigned
representatives for each E from zero through Total, with IO=Total-E.

Canonicalization and local deduplication run on eight OpenMP workers by
default, distributing both parents and endpoint pairs. Each worker owns a
linear-probe set; merging the sets and sorting the layer are serial. Only
the current and next layers are retained by the generator.

The executable prints each layer's unsigned graph count and signed dimension
for (c,d)=(0,1), plus cumulative elapsed time, using fwrite. Dimension counting
also uses eight workers. These are chain-space dimensions, not cohomology.
The tests compare every layer against direct exhaustive array enumeration
and compare one-thread and eight-thread results.

## Cohomology with independent hair permutations

```sh
make -C hqpGraphGeneration invariant-cohomology WEIGHT=4
build/hqp_connected_cohomology_w4 > dimensions.tsv 2> progress.log
```

`invariant_cohomology.cpp` computes the full weight-W complex in parity
(c,d)=(0,1), with connected graphs only. Weight is `IO+E-V`, and degree
is `V-W`. It generates all vertex layers 1 through W using the connected
tree-and-gluing generator. Every raw split is canonicalized in the ordinary hair
coinvariants; equal targets are collected with integer coefficients.
The code verifies descent through sign-zero parents and checks d²=0 over Z.
Ranks use the existing deterministic sparse elimination over F32783.
Generation and matrix construction use eight workers; independent arity
ranks also run on eight workers. A single elimination remains serial.
Only neighboring vertex bases and differential matrices are retained.

## Connected generation with unlabeled hairs (current pipeline)

```sh
make -C hqpGraphGeneration connected V=6 TOTAL=12
build/hqp_connected_V6_T12
make -C hqpGraphGeneration test-connected
```

`ConnectedGenerator.hpp::generate_connected<V,Total>(visit, threads=8)`
starts with a corolla with `IO=Total-V+1`. It splits vertices until there
are V vertices, yielding exactly the tree layer E=V-1. Each intermediate
layer is canonicalized under independent hair permutations and deduplicated
using worker-local linear-probe sets. Then the shared invariant gluing
routine joins every available input/output endpoint pair, including pairs
at the same vertex, until IO=0. Splitting a tree and gluing within a connected
graph preserve connectedness, so no connectivity filter is needed.

All connected balanced graphs occur: cutting edges outside a spanning tree
produces a tree in the initial layer. Sign-zero parents are retained during
generation. Eight workers handle splitting/gluing/canonicalization; set
merging and final sorting remain serial. Old disconnected counts are historical
results, not results for this connected pipeline.

For degrees 0,-1,-2 use Total=2V,2V+1,2V+2 respectively. The printed dimensions
are chain dimensions. Connected cohomology uses the invariant-cohomology target
above, with connectedness built into basis generation.

Invariant hair gluing merges private worker sets after each batch of 65,536
parents. This bounds temporary duplicate storage instead of retaining eight
potentially overlapping full-layer sets. The global deduplication set spans
all batches. Tests explicitly check duplicates crossing a batch boundary.

## Block Wiedemann ranks (current invariant cohomology solver)

```sh
make -C hqpGraphGeneration invariant-cohomology-case WEIGHT=8 V=7
build/hqp_connected_cohomology_w8_V7 output/hqp_block_ranks > results.tsv 2> run.log
make -C hqpGraphGeneration test-block-rank
```

The first executable argument is a shared rank/checkpoint directory. An optional
second argument imports a previous TSV for the same weight, vertex count,
parity and field; use only results from the same mathematical complex. Imported
rows are checked against the newly generated dimensions. Existing completed
ranks need not be recomputed. The original integer matrix entries and dimensions
are fingerprinted for checkpoint/cache names. The field and solver parameters
are checked by the stored header. Sharing the directory reuses a differential's
rank across adjacent cohomology requests.

Each rank uses the existing block Wiedemann solver with block size 16, one
trial, eight threads, and random diagonal preconditioning. The smaller matrix
dimension is put on the domain side. Krylov, recurrence, validation and completed
rank states use the existing checkpoint stack, with 60-second checkpoint
intervals. Checkpoint events are logged with fwrite. Ranks are probabilistic
finite-field estimates; small-case tests compare them with deterministic ranks.
No Gaussian elimination is used by the invariant cohomology production runner.

Matrix coefficients are reduced to the field without int8 narrowing. The
contiguous compressed matrix and its stored transpose support parallel row
products. Graph splitting, hair gluing, canonicalization, signed basis filtering,
basis array filling, differential mapping and matrix packing use eight threads.
Merging generation sets, sorting, prefix scans, and the current d² check remain
serial. Rank jobs run sequentially, with eight threads within each job.

## Generate and save connected graph sets only

```sh
make -C hqpGraphGeneration save-connected V=6 TOTAL=12
build/hqp_save_connected_V6_T12 results/hqp_connected_graph_files/V6_H24
make -C hqpGraphGeneration test-graph-files
```

TOTAL counts incoming half-edges, equivalently IO+E; the complete array has
2*TOTAL bytes. These executables generate connected unsigned hair-invariant
orbits only. They neither construct differentials nor compute ranks or homology.
No signed-basis filtering is applied; sign-zero parents and outputs are retained.
Trees are generated first, followed by all input/output attachment gluings,
with eight workers. Each complete sorted hair-arity layer is saved separately.

GraphFiles.hpp writes a set header (version 1, connected unsigned hair-orbit
semantics), the Graph::serialize_header() metadata, a uint64 count, then the
raw arrays in bulk. hqpGraph headers identify IO,E,V,c,d and index byte size.
There are no coefficients or field payloads. Each half-edge is one byte;
there is no compression. Files use the project's fwrite/pread stack. A .tmp
file is renamed after closing; incomplete writes are not published as .bin.
`read_graph_set<Graph>` checks headers and payload length before reading.

Logs contain graph counts, exact file sizes, cumulative elapsed time, writing
time, and peak resident memory. The survey script in results/hqp_connected_graph_files
has no imposed process-memory cap and stops at the first failed size,
retaining every completed layer file. No differential or solver is part of it.
