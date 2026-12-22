"""Read small parts of large public files over HTTP ranges, with a block cache on disk.

A planetary ephemeris or mosaic can exceed a gigabyte while one scene needs a few
kilobytes of it. Every reader in this folder goes through this class, so a second
scene at the same place and time needs no network at all.
"""
import hashlib
import http.client
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import tempfile
import time
import urllib.error
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT/'.build/remote'
BLOCK = 1 << 16


class Offline(ValueError):
    """The bytes are not cached and network access was not requested."""


def store(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
    os.replace(f.name, path)


class Remote:
    def __init__(self, url, online=False, block=BLOCK):
        self.url, self.online, self.block = url, online, block
        self.folder = CACHE/hashlib.sha256(f'{url} {block}'.encode()).hexdigest()[:20]
        self.touched = {}
        meta = self.folder/'meta.json'
        if meta.exists():
            self.meta = json.loads(meta.read_text())
        else:
            self.meta = self._describe()
            store(meta, json.dumps(self.meta, indent=2).encode())
        self.size = self.meta['size']

    def _open(self, headers):
        if not self.online:
            raise Offline(f'{Path(self.url).name} is not cached for this scene. Use --online once.')
        for attempt in range(4):
            try:
                return urllib.request.urlopen(urllib.request.Request(self.url, headers=headers), timeout=60)
            except urllib.error.HTTPError as e:
                if e.code < 500 or attempt == 3:
                    raise ValueError(f'{self.url} answered HTTP {e.code}') from e
            except OSError as e:
                if attempt == 3:
                    raise ValueError(f'Cannot reach {self.url}: {e}') from e
            time.sleep(2**attempt)

    def _describe(self):
        with self._open({'Range': 'bytes=0-0'}) as r:
            span = r.headers.get('Content-Range', '')
            if not span.startswith('bytes 0-0/'):
                raise ValueError('Server does not support byte ranges: '+self.url)
            return dict(url=self.url, size=int(span.split('/')[1]), etag=r.headers.get('ETag'),
                        modified=r.headers.get('Last-Modified'))

    def _fetch(self, first, last):
        """Download consecutive missing blocks with one request."""
        lo, hi = first*self.block, min(self.size, (last+1)*self.block)
        headers = {'Range': f'bytes={lo}-{hi-1}'}
        if self.meta['etag']:
            # A replaced product must never be mixed with older cached blocks.
            headers['If-Match'] = self.meta['etag']
        for _ in range(4):
            try:
                with self._open(headers) as r:
                    data = r.read()
            except (http.client.HTTPException, OSError):
                continue  # The connection dropped in the middle of the block.
            if len(data) == hi-lo:
                break
        else:
            raise ValueError('Incomplete transfer from '+self.url)
        for k in range(first, last+1):
            store(self.folder/str(k), data[(k-first)*self.block:(k-first+1)*self.block])

    def prefetch(self, spans):
        """Load many (offset, length) spans, merging neighbours, with parallel requests."""
        need = sorted({k for o, n in spans if n > 0 for k in range(o//self.block, (o+n-1)//self.block+1)
                       if not (self.folder/str(k)).exists()})
        runs = []
        for k in need:
            if runs and k == runs[-1][1]+1 and k-runs[-1][0] < 256:
                runs[-1][1] = k
            else:
                runs.append([k, k])
        if runs:
            with ThreadPoolExecutor(24) as pool:
                list(pool.map(lambda run: self._fetch(*run), runs))

    def read(self, offset, length):
        if offset < 0 or length < 0 or offset+length > self.size:
            raise ValueError('Read outside '+self.url)
        if not length:
            return b''
        self.prefetch([(offset, length)])
        first, last = offset//self.block, (offset+length-1)//self.block
        data = b''.join((self.folder/str(k)).read_bytes() for k in range(first, last+1))
        out = data[offset-first*self.block:][:length]
        self.touched[offset, length] = hashlib.sha256(out).hexdigest()
        return out

    def provenance(self):
        """What was actually used: the product, its revision and a digest of the bytes read."""
        joined = json.dumps(sorted([*k, v] for k, v in self.touched.items()))
        return dict(url=self.url, etag=self.meta['etag'], modified=self.meta['modified'],
                    bytes_read=sum(n for _, n in self.touched),
                    sha256=hashlib.sha256(joined.encode()).hexdigest(),
                    digest='SHA-256 over the list of offset, length and SHA-256 of each range read')
