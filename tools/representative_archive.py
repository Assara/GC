#!/usr/bin/env python3
"""Portable, mmap-readable archives of enumerated graph representatives."""
import argparse
import contextlib
import hashlib
import json
import mmap
import os
from pathlib import Path
import re
import shutil
import struct

MAGIC = b'GCRES001'
PREFIX = struct.Struct('<8sII')
FORMATS = {1: '<B', 2: '<H', 4: '<I', 8: '<Q'}
FILES = ('graphs.bin', 'coefficients.bin', 'automorphisms.bin', 'metadata.txt')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def width(value):
    return next(n for n in FORMATS if value < 1 << (8*n))


@contextlib.contextmanager
def writer(path, header, size):
    header = dict(header, format_version=1, byte_order='little', payload_bytes=size)
    raw = json.dumps(header, sort_keys=True, separators=(',', ':')).encode()
    offset = (PREFIX.size + len(raw) + 63) // 64 * 64
    temporary = Path(str(path) + '.tmp')
    with temporary.open('x+b') as f:
        os.posix_fallocate(f.fileno(), 0, offset+size)
        with mmap.mmap(f.fileno(), offset+size) as data:
            PREFIX.pack_into(data, 0, MAGIC, len(raw), offset)
            data[PREFIX.size:PREFIX.size+len(raw)] = raw
            yield data, offset
            data.flush()
        os.fsync(f.fileno())
    os.replace(temporary, path)


@contextlib.contextmanager
def reader(path):
    with Path(path).open('rb') as f:
        with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
            require(len(data) >= PREFIX.size, 'truncated archive')
            magic, size, offset = PREFIX.unpack_from(data)
            require(magic == MAGIC and PREFIX.size+size <= offset <= len(data)
                    and offset % 64 == 0, 'invalid archive header')
            h = json.loads(data[PREFIX.size:PREFIX.size+size])
            require(h['format_version'] == 1 and h['byte_order'] == 'little', 'unsupported format')
            require(len(data)-offset == h['payload_bytes'], 'payload length mismatch')
            yield h, data, offset


def records(path, header):
    with Path(path).open() as f:
        require(f.readline().rstrip('\n') == header, 'unexpected TSV header: '+str(path))
        for line in f:
            yield line.split()


def pack(source, destination):
    source, destination = Path(source), Path(destination)
    text = (source/'metadata.txt').read_text()
    def number(key):
        found = re.search(r'\b'+key+r'=(\d+)\b', text)
        require(found is not None, 'missing metadata: '+key)
        return int(found[1])
    n, count, v, loop, p = (number(k) for k in ('columns', 'nullity', 'vertices', 'loop', 'prime'))
    parity = re.search(r'\bparity=(even|odd)\b', text)
    require(parity is not None and n > 0 and count > 0 and 0 < v <= 256 and 2 <= p < 2**64,
            'invalid representative metadata')
    e = loop+v-1
    require(e > 0, 'invalid edge count')
    destination.mkdir(parents=True, exist_ok=False)
    base = dict(graph_count=n, vertices=v, edges=e, loops=loop, parity=parity[1],
                enumeration_integer_bits=32 if n <= 2**32 else 64,
                enumeration='zero_based_record_order')
    with writer(destination/'graphs.bin', dict(base, kind='graph_basis', half_edge_bits=8,
                layout='graph_major_ordered_endpoint_pairs', directed=False,
                orientation='edge order and endpoint directions preserved'), n*2*e) as (data, offset):
        seen = 0
        for fields in records(source/'basis.tsv', 'basis_id\tordered_directed_edges'):
            require(int(fields[0]) == seen and seen < n and len(fields) == e+1, 'invalid graph enumeration')
            endpoints = [int(x) for edge in fields[1:] for x in edge.split(',')]
            require(len(endpoints) == 2*e and all(0 <= x < v for x in endpoints), 'invalid half-edge endpoints')
            data[offset+seen*2*e:offset+(seen+1)*2*e] = bytes(endpoints)
            seen += 1
        require(seen == n, 'missing graph records')
    basis_hash = digest(destination/'graphs.bin')
    cw = width(p-1)
    scalar = struct.Struct(FORMATS[cw])
    with writer(destination/'coefficients.bin', dict(base, kind='coefficients', vector_count=count,
                coefficient_bits=cw*8, coefficient_signed=False, layout='vector_major_dense',
                field=dict(kind='prime', modulus=p, representation='least_nonnegative_residue'),
                basis_sha256=basis_hash), count*n*cw) as (data, offset):
        for fields in records(source/'vectors.tsv', 'vector_id\tbasis_id\tcoefficient_mod_p'):
            require(len(fields) == 3, 'invalid coefficient row')
            j, i, c = map(int, fields)
            require(0 <= j < count and 0 <= i < n and 0 < c < p, 'coefficient out of range')
            at = offset+(j*n+i)*cw
            require(scalar.unpack_from(data, at)[0] == 0, 'duplicate coefficient')
            scalar.pack_into(data, at, c)
    maximum = max(int(row[1]) for row in records(source/'automorphisms.tsv', 'basis_id\tautomorphism_order'))
    aw = width(maximum); scalar = struct.Struct(FORMATS[aw])
    with writer(destination/'automorphisms.bin', dict(base, kind='automorphism_orders',
                integer_bits=aw*8, integer_signed=False, layout='graph_major', basis_sha256=basis_hash), n*aw) as (data, offset):
        seen = 0
        for fields in records(source/'automorphisms.tsv', 'basis_id\tautomorphism_order'):
            require(len(fields) == 2, 'invalid automorphism row')
            i, a = map(int, fields)
            require(i == seen and i < n and a > 0, 'invalid automorphism enumeration')
            scalar.pack_into(data, offset+i*aw, a); seen += 1
        require(seen == n, 'missing automorphism orders')
    shutil.copyfile(source/'metadata.txt', destination/'metadata.txt')
    manifest = dict(format='GCRES001', files={name:digest(destination/name) for name in FILES},
                    source_tsv_sha256={name:digest(source/name) for name in
                        ('basis.tsv', 'vectors.tsv', 'automorphisms.tsv', 'metadata.txt')})
    (destination/'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
    fd = os.open(destination, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)
    verify(destination)
    return manifest


def verify(directory):
    directory = Path(directory)
    manifest = json.loads((directory/'manifest.json').read_text())
    require(manifest['format'] == 'GCRES001' and set(manifest['files']) == set(FILES), 'invalid manifest')
    for name in FILES:
        require(digest(directory/name) == manifest['files'][name], 'checksum mismatch: '+name)
    headers = {}
    for name, kind in zip(FILES[:3], ('graph_basis', 'coefficients', 'automorphism_orders')):
        with reader(directory/name) as (h, data, offset):
            require(h['kind'] == kind, 'wrong payload kind')
            headers[name] = h
    g, c, a = (headers[name] for name in FILES[:3])
    require(g['half_edge_bits'] == 8 and g['layout'] == 'graph_major_ordered_endpoint_pairs', 'unsupported graph encoding')
    require(c['layout'] == 'vector_major_dense' and not c['coefficient_signed']
            and a['layout'] == 'graph_major' and not a['integer_signed'], 'unsupported scalar encoding')
    for h in (c, a):
        require(h['basis_sha256'] == manifest['files']['graphs.bin'], 'wrong graph basis')
        for key in ('graph_count', 'vertices', 'edges', 'loops', 'parity', 'enumeration_integer_bits', 'enumeration'):
            require(h[key] == g[key], 'inconsistent metadata: '+key)
    n, e = g['graph_count'], g['edges']
    require(n > 0 and 0 < g['vertices'] <= 256 and e == g['loops']+g['vertices']-1, 'invalid graph dimensions')
    require(g['payload_bytes'] == n*2*e, 'invalid graph payload size')
    field = c['field']; cw = c['coefficient_bits']//8; aw = a['integer_bits']//8
    require(c['coefficient_bits'] in (8,16,32,64) and a['integer_bits'] in (8,16,32,64), 'invalid integer widths')
    require(field['kind'] == 'prime' and field['representation'] == 'least_nonnegative_residue'
            and 2 <= field['modulus'] <= 1 << (8*cw), 'invalid finite field')
    require(c['vector_count'] > 0 and c['payload_bytes'] == n*c['vector_count']*cw
            and a['payload_bytes'] == n*aw, 'invalid scalar payload size')
    with reader(directory/'graphs.bin') as (_, data, offset):
        # Chunked byte validation keeps memory bounded for large bases.
        for first in range(offset, len(data), 1024*1024):
            require(max(data[first:first+1024*1024], default=0) < g['vertices'], 'endpoint out of range')
    for name, size, bound in (('coefficients.bin', cw, field['modulus']), ('automorphisms.bin', aw, None)):
        with reader(directory/name) as (_, data, offset):
            scalar = struct.Struct(FORMATS[size])
            for i in range(offset, len(data), size):
                value = scalar.unpack_from(data, i)[0]
                require(value < bound if bound else value > 0, 'invalid scalar value')
    return headers


def unpack(directory, destination):
    directory, destination = Path(directory), Path(destination)
    verify(directory)
    destination.mkdir(parents=True, exist_ok=False)
    with reader(directory/'graphs.bin') as (h, data, offset), (destination/'basis.tsv').open('w') as out:
        out.write('basis_id\tordered_directed_edges\n'); e=h['edges']
        for i in range(h['graph_count']):
            row=data[offset+i*2*e:offset+(i+1)*2*e]
            out.write(str(i)+''.join(f'\t{row[j]},{row[j+1]}' for j in range(0,2*e,2))+'\n')
    with reader(directory/'coefficients.bin') as (h, data, offset), (destination/'vectors.tsv').open('w') as out:
        out.write('vector_id\tbasis_id\tcoefficient_mod_p\n'); n=h['graph_count']; w=h['coefficient_bits']//8
        scalar=struct.Struct(FORMATS[w])
        for j in range(h['vector_count']):
            for i in range(n):
                value=scalar.unpack_from(data,offset+(j*n+i)*w)[0]
                if value: out.write(f'{j}\t{i}\t{value}\n')
    with reader(directory/'automorphisms.bin') as (h, data, offset), (destination/'automorphisms.tsv').open('w') as out:
        out.write('basis_id\tautomorphism_order\n'); w=h['integer_bits']//8; scalar=struct.Struct(FORMATS[w])
        for i in range(h['graph_count']):
            out.write(f'{i}\t{scalar.unpack_from(data,offset+i*w)[0]}\n')
    shutil.copyfile(directory/'metadata.txt', destination/'metadata.txt')
    manifest=json.loads((directory/'manifest.json').read_text())
    for name, expected in manifest['source_tsv_sha256'].items():
        require(name in ('basis.tsv','vectors.tsv','automorphisms.tsv','metadata.txt'), 'invalid source filename')
        require(digest(destination/name) == expected, 'round-trip checksum mismatch: '+name)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('operation', choices=('pack','verify','unpack'))
    parser.add_argument('source', type=Path)
    parser.add_argument('destination', type=Path, nargs='?')
    args=parser.parse_args()
    if args.operation == 'verify':
        print(json.dumps(verify(args.source), indent=2, sort_keys=True))
    else:
        require(args.destination is not None, 'destination required')
        globals()[args.operation](args.source, args.destination)
        print(args.operation+' verified: '+str(args.destination))


if __name__ == '__main__':
    main()
