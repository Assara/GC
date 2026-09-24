# I/O and errors

Project builds use `-fno-exceptions`. Fatal input, dimension, corruption, and I/O
errors call `gc_io::fail`: write a diagnostic to stderr and exit with status 1.
Recoverable operations retain their existing bool/optional/status results.
Checkpoint capacity failures save before exiting; restart with more capacity.
Tests check rejection and interruption in child processes, then resume from disk.

The serialization stack has three parts:

- `File.hpp`: buffered `pread` and `fwrite`. Small reads share one lazily allocated
  64 KiB buffer; reads of at least 64 KiB bypass it and fill caller-owned memory
  directly. `read_at` leaves the sequential cursor unchanged. Short/interrupted
  reads are handled. `contents()` optionally loads the whole file separately.
  Input files must remain unchanged while open; buffered bytes are a cached view.
- `Archive.hpp`: headers, typed sections, field metadata and CRC32C, all using
  `File.hpp`. Array payloads stream directly from/to their existing allocations.
  Checksum verification uses a fixed 64 KiB buffer, not a full archive copy.
- Component serializers: graph records, sparse matrices, vector blocks and solver
  state define their own layouts on top of those shared operations. Raw graph
  files remain headerless half-edge bytes.

Output `flush()` makes buffered writes visible; `sync()` explicitly requests durable
storage with `fsync`. Closing ordinary output does not force disk synchronization.
Archives sync and close their temporary file before renaming it; checkpoint slot
selection remains the responsibility of the checkpoint manager. The archive byte
format and version are unchanged, including checksums.

`Text.hpp` contains text parsing and formatting for metadata and tools, separate
from binary serialization.

`Filesystem.hpp` supplies shared directory and file operations. Directory creation
retains mode 0700; recursive removal uses the standard error-code overload and
never follows symlinks. Kernel memory-budget files use checked `read`, because
procfs/cgroup files do not have ordinary file sizes.
C++ streams are used only for diagnostic/progress logs and log-capture tests.

`LinearProbeTable.hpp` uses `linear_probe_set` to index stable keyed values.
Its sorted pointer index retains deterministic stage/group iteration; keys are
immutable. Removing a stage rebuilds the small index, not the stored graph sets.

## Composable object serialization

`Serialization.hpp` defines optional `Serializable` and `Deserializable` concepts:

```cpp
static void serialize_header(gc_io::output&);
void serialize_raw(gc_io::output&) const;
static void deserialize_header(gc_io::input&); // checks the expected type/encoding
static T deserialize_raw(gc_io::input&);
```

Use `gc_io::serialize(out, value)` and `gc_io::deserialize<T>(in)` to write/check
all headers before processing the raw payload. They operate on one object at the
current cursor; multiple objects can share a file. For a single-object file,
`in.peek() == -1` checks that there are no trailing bytes. Raw methods alone assume
the enclosing caller has already written/checked the header.

Headers encode: an unsigned 64-bit little-endian identifier length, identifier
bytes, an unsigned 64-bit little-endian parameter count, then parameter words of
the same width and byte order. The first parameter is the format version (1).
Type identifiers are explicit strings, independent of compiler names/reflection.

- `Graph`: version, vertices, edges, outgoing hairs, incoming hairs, c, d,
  endpoint width, then the field type's header. Signed c/d values are converted
  modulo 2^64. Raw data is exactly the ordered half-edge array, one byte per entry.
- Each supported prime field: class identifier, version, prime, coefficient width
  in bytes, native byte order (0=little, 1=big). Raw data is its canonical unsigned
  residue using `serialized_value_type`. Readers reject incompatible encodings
  and residues outside the field; they do not silently reduce invalid values.
- `BasisElement`: version, followed by its value and coefficient type headers.
  Raw data is the value payload followed by the coefficient payload, without padding.
- `LinComb`: version and count width (8), followed by the element header once.
  Raw data is the little-endian 64-bit term count followed by element payloads.
- `GC`: delegates both header and raw data directly to LinComb. The two types
  have identical file formats and can read each other's output.

Deserialization retains term order, duplicate terms, zero coefficients and graph
orientation. It does not invoke standardization or merging. LinComb reserves its
term storage once from the saved count. Serialization methods are constrained
individually: ordinary BasisElement/LinComb algebra needs no serialization support.
The deprecated Boost rational type is not extended.

This is a new object format. It does not replace or reinterpret existing checkpoint,
headerless graph, TSV or GCRES001 result files. These object methods do not add a
checksum; the versioned header checks are type/encoding checks, not corruption
checks for otherwise valid payloads.
