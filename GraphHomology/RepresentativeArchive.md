# Portable representative archives (GCRES001)

These archives preserve the ordered graph basis and canonical finite-field
residues, independently of C++ object layouts, compiler, or host endianness.
The reader/writer is `tools/representative_archive.py` (Python standard library).
This is a result format, separate from resumable solver checkpoints.

Each binary file has this envelope:

| Offset | Encoding | Meaning |
|---:|---|---|
| 0 | 8 bytes | ASCII `GCRES001` |
| 8 | little-endian uint32 | JSON header length in bytes |
| 12 | little-endian uint32 | Payload offset from the start of the file |
| 16 | UTF-8 JSON | Header |
| after header | zero bytes | Padding up to a multiple of 64 bytes |
| payload offset | packed records | Payload described below |

Every header records `format_version=1`, `byte_order=little`, `payload_bytes`,
`graph_count`, `vertices`, `edges`, `loops`, `parity`, `enumeration_integer_bits`,
and `enumeration=zero_based_record_order`. There is no padding between records.
Basis IDs are implicit ordinal positions; the enumeration width records the
integer width needed by a consumer, without storing redundant IDs.

## Graph basis: graphs.bin

`kind=graph_basis`, `half_edge_bits=8`,
`layout=graph_major_ordered_endpoint_pairs`.

Each graph is exactly `2 * edges` unsigned bytes:

```
u_0 v_0 u_1 v_1 ... u_(E-1) v_(E-1)
```

Vertices are numbered from zero. Endpoint directions and edge order are retained
exactly, including their orientation significance, although the underlying
graphs are undirected. No graph relabeling or re-standardization is performed.

## Coefficients: coefficients.bin

`kind=coefficients`, `layout=vector_major_dense`, `vector_count`,
`coefficient_bits`, and `coefficient_signed=false`.

The `field` object identifies `kind=prime`, its exact integer `modulus`, and
`representation=least_nonnegative_residue`. The stored integer width is the
smallest of 8, 16, 32, or 64 bits that holds every residue. It need not match the
in-memory C++ field size. In particular, F_32783 uses unsigned 16-bit coefficients.

Vector 0's N coefficients come first, then vector 1's N coefficients, etc.
Zero coefficients are explicitly stored. For vector j and graph i, its byte
position is `payload_offset + (j * graph_count + i) * coefficient_bits / 8`.

`basis_sha256` identifies the entire graphs.bin file, including its header.
A coefficient file cannot silently be attached to another graph enumeration.

## Automorphisms: automorphisms.bin

`kind=automorphism_orders`, `layout=graph_major`, `integer_bits`,
`integer_signed=false`, and `basis_sha256`. Stores one positive integer order
per graph using the smallest supported unsigned width. These are ordinary
integers, not finite-field residues. They allow recovering our weighted pairing
and coordinate conversions without recomputing graph symmetries.

## Integrity and recovery

`manifest.json` holds SHA-256 hashes of all three binaries and the original
`metadata.txt`, plus hashes of the original four TSV/metadata files. `verify`
checks payload lengths, field and width descriptions, endpoints, residue ranges,
positive automorphism orders, hashes, and basis linkage. `unpack` additionally
checks that all reconstructed source files match their original hashes exactly.

```bash
python3 tools/representative_archive.py pack SOURCE_RESULT NEW_ARCHIVE_DIRECTORY
python3 tools/representative_archive.py verify ARCHIVE_DIRECTORY
python3 tools/representative_archive.py unpack ARCHIVE_DIRECTORY NEW_RESULT_DIRECTORY
python3 tools/test_representative_archive.py
```

Writers allocate the complete file before mmap writes, flush and fsync it, then
rename the temporary file. A manifest is published after all payloads exist.
Readers use read-only mmap. Output directories must be new, so packing/unpacking
cannot overwrite preserved results. SHA-256 detects accidental damage, not a
malicious replacement of both payloads and their manifest.
