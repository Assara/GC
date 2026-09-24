# I/O

| File | Responsibility |
|---|---|
| `File.hpp` | Buffered byte input/output. Small reads share 64 KiB; large reads bypass the buffer. |
| `Serialization.hpp` | Optional object concepts, versioned headers, and header/raw dispatch. |
| `Checkpoint.hpp` | CRC32C verification and temporary-file publication, using the same byte I/O and object serializers. |
| `Text.hpp` | Text parsing/formatting used by tools, reports, and metadata. |
| `Filesystem.hpp` | Checked directory creation, removal, copying, and renaming. |

Invalid headers, data, mathematical invariants and fatal I/O failures call
`std::abort()` directly. There is no error-reporting layer.

## Composable object serialization

```cpp
template<class Stream> static void T::serialize_header(Stream&);
void T::serialize_raw(gc_io::output&) const;
static T T::deserialize_raw(gc_io::input&);
```

Each type defines its header once. It calls `gc_io::header(io, identifier, params)`
and its template arguments' header methods. Output writes those values; input
checks the same values. There is no separate reader-side header definition.

`gc_io::serialize(out, value)` writes the header, then the payload.
`gc_io::deserialize<T>(in)` validates the header, then reads the payload.
Both operate at the current cursor. `in.peek() == -1` checks for trailing data.
Serialization methods are optional; ordinary algebra does not require them.

Headers contain a uint64 identifier length, identifier bytes, a uint64 parameter
count, then uint64 parameters. These integers are little-endian; the first
parameter is version 1. Identifiers are explicit, not generated from compiler names.

| Type | Header after identifier | Raw payload |
|---|---|---|
| `Graph` | Version, V, E, outgoing/incoming hairs, c, d, endpoint byte width; field header | Ordered half-edge bytes |
| Prime field | Version, prime, coefficient byte width, byte order (0=little, 1=big) | Canonical unsigned residue in `serialized_value_type` |
| `BasisElement<T,K>` | Version; T header; K header | T payload, then K payload |
| `LinComb<T,K>` | Version, count width (8); element header once | Little-endian uint64 term count, then element payloads |
| `GC` | Exactly its LinComb header | Exactly its LinComb payload |

Signed c/d parameters are converted modulo 2^64. Records have no padding.
Readers preserve order, duplicate terms, zero coefficients, and graph orientation.
They reject incompatible headers, truncated reads, invalid endpoints and residues.
Bare object files have no checksum. Checkpoints wrap these serializers with a
`GCCheckpoint` version-1 header and an eight-byte CRC32C trailer. Old checkpoints
are not supported. The saved LinComb representatives keep their existing format.

Context-dependent solver state implements an in-place `deserialize_raw(in)`.
`gc_io::deserialize_into(in, state)` checks its static header before restoring into
the existing allocation, including when the new workspace has larger capacity.

## File operations

`flush()` drains output buffering; `sync()` also calls fsync. Ordinary close does
not force disk synchronization. Checkpoints checksum and sync/close a temporary file before rename.
`read_at()` does not move the sequential cursor. `contents()` allocates a separate
whole-file copy; ordinary small reads allocate only the reusable buffer. Input
files must remain unchanged while open. `read_text()` handles procfs/cgroup files
whose reported size does not describe their contents.
