import json
from pathlib import Path
import tempfile
import unittest
import representative_archive as archive


class ArchiveTest(unittest.TestCase):
    def fixture(self, root):
        source=root/'source'; source.mkdir()
        (source/'metadata.txt').write_text('loop=3 vertices=4 parity=even prime=32783\ncolumns=2 nullity=2\n')
        (source/'basis.tsv').write_text('basis_id\tordered_directed_edges\n0\t0,1\t0,2\t0,3\t1,2\t1,3\t2,3\n1\t3,2\t1,3\t1,2\t0,3\t0,2\t0,1\n')
        (source/'vectors.tsv').write_text('vector_id\tbasis_id\tcoefficient_mod_p\n0\t0\t32782\n1\t0\t1\n1\t1\t12345\n')
        (source/'automorphisms.tsv').write_text('basis_id\tautomorphism_order\n0\t24\n1\t24\n')
        return source

    def test_exact_round_trip_and_layout(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary); source=self.fixture(root); dest=root/'archive'
            archive.pack(source,dest); archive.unpack(dest,root/'restored')
            with archive.reader(dest/'graphs.bin') as (h,data,offset):
                self.assertEqual(h['half_edge_bits'],8)
                self.assertEqual(data[offset:offset+4],bytes([0,1,0,2]))
            with archive.reader(dest/'coefficients.bin') as (h,data,offset):
                self.assertEqual(h['field']['modulus'],32783)
                self.assertEqual(h['coefficient_bits'],16)
                self.assertEqual(data[offset:offset+4],bytes([14,128,0,0]))
            for path in source.iterdir():self.assertEqual(path.read_bytes(),(root/'restored'/path.name).read_bytes())

    def test_corruption_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);source=self.fixture(root);dest=root/'archive';archive.pack(source,dest)
            with (dest/'coefficients.bin').open('r+b') as f:
                f.seek(-1,2);f.write(b'\xff')
            with self.assertRaisesRegex(ValueError,'checksum mismatch'):archive.verify(dest)

    def test_wrong_basis_rejected_even_with_updated_file_checksum(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);source=self.fixture(root);dest=root/'archive';archive.pack(source,dest)
            path=dest/'coefficients.bin';data=path.read_bytes()
            basis_hash=archive.digest(dest/'graphs.bin').encode();path.write_bytes(data.replace(basis_hash,b'0'*64))
            manifest=json.loads((dest/'manifest.json').read_text());manifest['files'][path.name]=archive.digest(path)
            (dest/'manifest.json').write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError,'wrong graph basis'):archive.verify(dest)

    def test_invalid_coefficient_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary);source=self.fixture(root)
            (source/'vectors.tsv').write_text('vector_id\tbasis_id\tcoefficient_mod_p\n0\t0\t32783\n')
            with self.assertRaisesRegex(ValueError,'out of range'):archive.pack(source,root/'archive')


if __name__ == '__main__':unittest.main()
