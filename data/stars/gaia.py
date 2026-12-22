"""Sum the light of all 1.8 billion Gaia DR3 stars into sky cells, and list the bright and near ones.

First step of build.py. Reads four columns (45 GB) of the copy that MAST keeps in the open bucket
stpubdata, which took 12 minutes on a fast connection. Needs `pip install pyarrow`.
"""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import io
from pathlib import Path
import re
import sys
import time
import urllib.parse
import urllib.request

import numpy as np

BUCKET = 'https://stpubdata.s3.amazonaws.com/'
PREFIX = 'gaia/gaia_dr3/public/hats/gaia/dataset/'
COLUMNS = ['_healpix_29', 'phot_g_mean_mag', 'bp_rp', 'parallax']


def get(url, start, stop):
    for attempt in range(6):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'Range': f'bytes={start}-{stop-1}'}), timeout=60) as f:
                data = f.read()
            if len(data) == stop-start:
                return data
        except OSError:
            pass
        time.sleep(.5*2**attempt)
    raise OSError('Cannot read '+url)


class Parts(io.RawIOBase):
    """A remote file of which only some byte ranges were fetched."""
    def __init__(self, size, parts):
        self.size, self.parts, self.at = size, parts, 0

    def readable(self):
        return True

    seekable = readable

    def tell(self):
        return self.at

    def seek(self, offset, whence=0):
        self.at = offset+(0, self.at, self.size)[whence]
        return self.at

    def read(self, n=-1):
        n = self.size-self.at if n < 0 else n
        for start, data in self.parts:
            if start <= self.at and self.at+n <= start+len(data):
                out = data[self.at-start:self.at-start+n]
                self.at += n
                return bytes(out)
        raise OSError('This range was not fetched')


def partition(job):
    import pyarrow.parquet as pq
    key, size, folder = job
    out = folder/(re.sub(r'\W+', '_', key.split('dataset/')[1])+'.npz')
    if out.exists():
        return
    url = BUCKET+key
    tail = get(url, max(0, size-600000), size)
    n = int.from_bytes(tail[-8:-4], 'little')+8
    if n > len(tail):
        tail = get(url, size-n, size)
    end = (size-len(tail), tail)
    meta = pq.read_metadata(Parts(size, [end]))
    index = {meta.row_group(0).column(i).path_in_schema: i for i in range(meta.num_columns)}
    spans = []
    for g in range(meta.num_row_groups):
        for c in COLUMNS:
            q = meta.row_group(g).column(index[c])
            start = min(q.data_page_offset, q.dictionary_page_offset or q.data_page_offset)
            spans.append((start, start+q.total_compressed_size))
    with ThreadPoolExecutor(12) as pool:
        data = list(pool.map(lambda s: get(url, *s), spans))
    file = pq.ParquetFile(Parts(size, [end]+[(s[0], d) for s, d in zip(spans, data)]), metadata=meta)
    # Some partitions of this copy hold rows twice.
    t = [file.read_row_group(g, columns=COLUMNS, use_threads=False) for g in range(meta.num_row_groups)]
    place, mag, color, parallax = (np.concatenate([g[c].to_numpy() for g in t]) for c in COLUMNS)
    once = np.unique(place, return_index=True)[1]
    once = once[np.isfinite(mag[once])]
    place, mag, color, parallax = place[once], mag[once], color[once], parallax[once]
    u, j = np.unique((place >> 42).astype(np.int64), return_inverse=True)  # HEALPix order 8, nested
    flux, known = 10**(-.4*(mag-10)), np.isfinite(color)
    cells = []
    for s, (lo, hi) in enumerate(((-9, 10), (10, 13), (13, 99))):
        q = flux*((mag >= lo) & (mag < hi))
        cells.append(np.stack([u, np.full(len(u), s), *(np.bincount(j, w, len(u)) for w in (q, q*np.where(known, color, 0), q*known))]))
    b = (mag < 10.2) | ((parallax > 20) & (mag < 15))
    single = np.c_[place[b].astype(float), mag[b], color[b], parallax[b]]
    c = np.hstack(cells)
    np.savez(out, u=c[0].astype(np.int64), s=c[1].astype(int), f=c[2:], b=single)


def main(folder):
    folder.mkdir(parents=True, exist_ok=True)
    keys, token = [], ''
    while True:
        text = urllib.request.urlopen(f'{BUCKET}?list-type=2&prefix={PREFIX}'+(f'&continuation-token={urllib.parse.quote(token)}' if token else '')).read().decode()
        keys += [(k, int(n), folder) for k, n in re.findall(r'<Key>([^<]*Npix[^<]*parquet)</Key>.*?<Size>(\d+)', text)]
        more = re.search('<NextContinuationToken>([^<]*)', text)
        if not more:
            break
        token = more[1]
    with ProcessPoolExecutor() as pool:
        for i, _ in enumerate(pool.map(partition, keys)):
            if i % 100 == 0:
                print(i, 'of', len(keys), flush=True)


if __name__ == '__main__':
    main(Path(sys.argv[1])/'gaia')
