"""Strict native fixtures plus isolated Python chunk-layout regressions."""

import importlib.util
from pathlib import Path
import subprocess
import sys
import types
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class ChunkLayoutTests(unittest.TestCase):
    def setUp(self):
        native = types.ModuleType("thebigbam_rs")
        native.decode_dense_chunk = lambda data, count=None: [1, 2]
        native.decode_sparse_chunk = lambda data: ([1], [2])
        spec = importlib.util.spec_from_file_location("isolated_blob_decoder", ROOT / "thebigbam/database/blob_decoder.py")
        self.decoder = importlib.util.module_from_spec(spec)
        with patch.dict(sys.modules, {"thebigbam_rs": native}):
            spec.loader.exec_module(self.decoder)
        self.decoder._validated_sparse_chunk = lambda data: ([1], [2], 0, None)

    def test_dense_coordinates_and_exact_counts(self):
        counts = []
        def decode(data, count):
            counts.append(count)
            return [7] * count
        with patch.object(self.decoder, "decode_dense_chunk", decode):
            result = self.decoder.decode_raw_chunks([(0,b"a"),(2,b"b")],1,4,total_values=10)
        self.assertEqual(counts, [4, 2])
        self.assertEqual(result["x"].tolist(), [0,1,2,3,8,9])
        self.assertEqual(result["y"].tolist(), [7]*6)

    def test_invalid_chunk_indices(self):
        for rows in [[(-1,b"a")],[(0,b"a"),(0,b"b")],[(1,b"a")]]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.decoder.decode_raw_chunks(rows,1,4,total_values=4)

    def test_sparse_bounds(self):
        for rows, length in [([(0,b"a")],1), ([(1,b"a")],8)]:
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                self.decoder.decode_raw_sparse_chunks(rows,1,4,total_values=length)

    def test_zoom_frame_lengths(self):
        for data in [b"", b"\x00", bytes(5)]:
            with self.subTest(data=data), self.assertRaises(ValueError):
                self.decoder._decode_zoom_level(data,True,10)
        self.assertEqual(self.decoder._decode_zoom_level(bytes(4),True,10), [])
        with self.assertRaises(ValueError):
            self.decoder._decode_zoom_level(bytes(3),False,1)
        with self.assertRaises(ValueError):
            self.decoder._read_sized_block(b"\x05\x00\x00\x00abc",0)


class NativeDecoderContract(unittest.TestCase):
    def test_contract_in_fresh_process(self):
        # Other tests install a native stub in sys.modules. A fresh process ensures
        # these assertions always exercise the rebuilt PyO3 extension itself.
        script = r"""
import pathlib, struct, sys
try:
    import thebigbam_rs as native
    import zstandard as zstd
except ImportError as error:
    print(error)
    sys.exit(42)
assert hasattr(native, "decode_integer_payload"), "Rebuild the Rust Python extension before running contract tests"
compress = zstd.ZstdCompressor().compress

def rejects(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("Malformed payload did not raise ValueError")

for line in pathlib.Path(sys.argv[1]).read_text().splitlines():
    if not line or line.startswith("#"):
        continue
    name, delta, count, hex_bytes, expected = line.split("\t")
    # The fixture uses actual tab separators.
    data = b"" if hex_bytes == "-" else bytes.fromhex(hex_bytes)
    call = lambda: native.decode_integer_payload(data, int(count), delta == "1")
    if expected == "error":
        rejects(call)
    else:
        values = [] if expected == "-" else list(map(int, expected.split(",")))
        assert call() == values, name
        assert native.decode_integer_payload(data, None, delta == "1") == values, name
        if delta == "1":
            assert native.decode_dense_chunk(compress(data), int(count)) == values

positions = compress(bytes([2, 4]))  # absolute positions 1, 3
values = compress(bytes([4, 7]))     # signed values 2, -4
frame = struct.pack("<II", 2, len(positions)) + positions + struct.pack("<I", len(values)) + values + b"\x00"
assert native.decode_sparse_chunk(frame, 0, 4) == ([1,3], [2,-4])
assert native.decode_sparse_chunk_with_metadata(frame) == ([1,3], [2,-4], 0, None)
assert native.decompress_blob(compress(b"test")) == b"test"
stats = bytes(2 * 12)
metadata_frame = compress(stats)
with_metadata = frame[:-1] + b"\x02" + struct.pack("<I", len(metadata_frame)) + metadata_frame
assert native.decode_sparse_chunk_with_metadata(with_metadata) == ([1,3], [2,-4], 2, stats)
rejects(lambda: native.decode_sparse_chunk(with_metadata[:-1]))
extra_metadata = compress(stats + b"x")
rejects(lambda: native.decode_sparse_chunk(frame[:-1] + b"\x02" + struct.pack("<I", len(extra_metadata)) + extra_metadata))
assert native.decode_sparse_chunk(bytes(4)) == ([], [])
assert native.decode_dense_chunk(compress(b""), 0) == []
for prefix in range(len(frame)):
    rejects(lambda: native.decode_sparse_chunk(frame[:prefix]))
for bad in [frame + b"x", bytes(5), b"", frame[:-1] + b"\x80"]:
    rejects(lambda: native.decode_sparse_chunk(bad))
rejects(lambda: native.decode_sparse_chunk(frame, 1, 4))
rejects(lambda: native.decode_sparse_chunk(frame, 0, 3))
rejects(lambda: native.decode_dense_chunk(b"not-zstd"))
rejects(lambda: native.decode_dense_chunk(compress(bytes([0,0])), 1))
rejects(lambda: native.decode_dense_chunk(compress(bytes([0])), 2))
"""
        # Raw nested script literals retain a single backslash for bytes and tabs.
        result = subprocess.run([sys.executable, "-c", script, str(ROOT / "tests/fixtures/blob_decoder_contract.tsv")], cwd=ROOT, text=True, capture_output=True)
        if result.returncode == 42:
            self.skipTest("Native decoder contract requires rebuilt extension and zstandard: " + result.stdout.strip())
        assert result.returncode == 0, result.stdout + result.stderr
