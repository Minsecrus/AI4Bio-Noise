"""Verify the first complete data member from the 8PQD archive, without extracting file paths."""
import argparse
import bz2
import hashlib
import io
import re
import runpy
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
src = runpy.run_path(str(HERE / 'sources.py'))
RAW = src['RAW']
URL = 'https://data.proteindiffraction.org/other/8pqd.tar.bz2'
PAGE = 'https://www.proteindiffraction.org/project/8pqd/'
LENGTH = 5220041802
CHUNK = 2 ** 23
SIZE = 19 * CHUNK
NAME = '8pqd/data/11AT05_w1_1_1_data_000017.h5'


def fetch_prefix(path):
    # This server accepts 8 MiB range requests. Refuse full-body responses.
    with path.with_suffix('.incomplete').open('wb') as f:
        for start in range(0, SIZE, CHUNK):
            end = start + CHUNK - 1
            req = urllib.request.Request(URL, headers={'Range': f'bytes={start}-{end}'})
            for trial in range(4):
                try:
                    with urllib.request.urlopen(req, timeout=45) as response:
                        if (response.status != 206 or
                                response.headers['Content-Range'] != f'bytes {start}-{end}/{LENGTH}'):
                            raise ValueError('Unexpected byte range or archive version')
                        payload = response.read(CHUNK)
                        if len(payload) != CHUNK:
                            raise ValueError('Truncated range')
                        f.write(payload)
                    break
                except (OSError, ValueError):
                    if trial == 3:
                        raise
                    time.sleep(2 ** trial)
    path.with_suffix('.incomplete').rename(path)


def member(path):
    # Concatenated bzip2 streams. The prefix ends mid-stream beyond the selected HDF5 file.
    output = io.BytesIO()
    stream = bz2.BZ2Decompressor()
    with path.open('rb') as f:
        for data in iter(lambda: f.read(2**20), b''):
            while data:
                output.write(stream.decompress(data))
                if output.tell() > 200 * 1024**2:
                    raise ValueError('Unexpected decompressed size')
                data = stream.unused_data
                if stream.eof:
                    stream = bz2.BZ2Decompressor()
    limit = output.tell()
    output.seek(0)
    with tarfile.open(fileobj=output, mode='r:') as tar:
        for item in tar:
            if item.name == NAME and item.isfile():
                if item.offset_data + item.size > limit:
                    raise ValueError('Partial HDF5 member')
                return tar.extractfile(item).read()
    raise ValueError('HDF5 member not found')


def fingerprint(path, url, name=None):
    with path.open('rb') as f:
        h = hashlib.sha256()
        for data in iter(lambda: f.read(2**20), b''):
            h.update(data)
    return dict(file=name or path.name, bytes=path.stat().st_size, sha256=h.hexdigest(), url=url)


def run(fetch=False, check=False):
    sys.path.insert(0,str(RAW/'deps'))
    import h5py
    import hdf5plugin  # register the compression filter
    import numpy as np
    page = RAW / '8pqd.html'
    prefix = RAW / '8pqd.tar.bz2.part'
    if fetch:
        RAW.mkdir(parents=True, exist_ok=True)
        if not page.exists():
            with urllib.request.urlopen(PAGE, timeout=45) as response:
                page.write_bytes(response.read())
        if not prefix.exists():
            fetch_prefix(prefix)
    text = page.read_text(encoding='utf-8')
    if URL not in text or '10.18430/m38pqd' not in text or not re.search(r'3600 \(1 - 3600\)',text):
        raise ValueError('Project metadata changed')
    if prefix.stat().st_size != SIZE:
        raise ValueError('Unexpected size')
    source = [fingerprint(page, PAGE), fingerprint(prefix, URL)]
    content = member(prefix)
    source.append(dict(file=NAME, bytes=len(content), sha256=hashlib.sha256(content).hexdigest(), url=URL))
    src['table']('frame_sources.csv',source,check)
    rows = []
    with h5py.File(io.BytesIO(content),'r') as archive:
        cube = archive['entry/data/data']
        lo, hi = map(int, (cube.attrs['image_nr_low'], cube.attrs['image_nr_high']))
        assert (lo,hi) == (1601,1700) and len(cube)==hi-lo+1
        for i in range(len(cube)):
            values = cube[i]
            rows.append(dict(frame=lo+i, height=values.shape[0], width=values.shape[1],
                             dtype=str(values.dtype), zeros=np.count_nonzero(values==0),
                             ones=np.count_nonzero(values==1), sha256=hashlib.sha256(values.tobytes()).hexdigest()))
    src['table']('frames.csv',rows,check)
    print(len(rows),'decoded frames, number of distinct pixel checksums:',len({r['sha256'] for r in rows}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--fetch',action='store_true')
    options = parser.parse_args()
    run(options.fetch,options.check)
