"""Read selected Gaur et al. Zenodo 23158823 entries from local HTTP byte ranges."""
import hashlib
import io
from pathlib import Path
import struct
import zipfile
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LOG = ROOT / "logs"
URL = "https://zenodo.org/records/23158823/files/SLAM-A-post-process-final_zenodo.zip?download=1"
SIZE = 1418153264
RANGES = [(26469975, 27262012), (29899296, 30042110), (1382845271, 1382930000),
          (1404798765, 1404827600), (1383603087, 1383603700)]


def read_entries():
    """Fetch bytes SIZE-524288 to SIZE-1 as t259_slam_directory.bin and RANGES as t260_lo-hi.bin."""
    tail = (LOG / "t259_slam_directory.bin").read_bytes()
    if hashlib.sha256(tail).hexdigest() != "4354ecd0cdeb8f09820f9dc0df7a35415cbe659156acd0687b3f00b81b7604a1":
        raise ValueError("ZIP directory")
    with zipfile.ZipFile(io.BytesIO(tail)) as archive:
        files = archive.infolist()
    for base, end in RANGES:
        chunk = (LOG / f"t260_{base}-{end}.bin").read_bytes()
        if len(chunk) != end-base+1:
            raise ValueError("byte range")
        for f in files:
            # zipfile has rebased the entry offsets to the tail.
            pos = f.header_offset + SIZE - len(tail) - base
            if pos < 0 or pos+30+f.compress_size > len(chunk) or f.is_dir():
                continue
            if not f.filename.endswith((".npz", ".nc", "README.md", "axis_B.py",
                                        "axis_B_metrics.json", "plot_effective_ripple_best.py")):
                continue
            n, m = struct.unpack_from("<HH", chunk, pos+26)
            if chunk[pos:pos+4] != b"PK\x03\x04" or chunk[pos+30:pos+30+n].decode() != f.filename:
                raise ValueError("local header")
            start = pos+30+n+m
            if f.compress_type != 8 or f.file_size > 2000000:
                raise ValueError("unexpected entry")
            data = zlib.decompress(chunk[start:start+f.compress_size], -15)
            if len(data) != f.file_size or zlib.crc32(data) != f.CRC:
                raise ValueError(f.filename)
            yield f.filename, data


if __name__ == "__main__":
    for name, data in read_entries():
        print(name, len(data), data[:8])
        if name.endswith(".npz"):
            with zipfile.ZipFile(io.BytesIO(data)) as f:
                for k in f.namelist():
                    with f.open(k) as h:
                        ver = np.lib.format.read_magic(h)
                        reader = {1: np.lib.format.read_array_header_1_0,
                                  2: np.lib.format.read_array_header_2_0}[ver[0]]
                        print(k, reader(h))
        if name.endswith(("README.md", ".py", ".json")):
            print(data.decode("utf-8").encode("ascii", "replace").decode())
        if name.endswith(".nc") and data.startswith(b"CDF"):
            from scipy.io import netcdf_file
            with netcdf_file(io.BytesIO(data), mmap=False) as nc:
                print([(k, v.shape) for k,v in nc.variables.items()])
