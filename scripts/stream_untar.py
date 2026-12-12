"""Download a large .tar over HTTP and unpack it on the fly: parallel, retrying, resumable.

Needed because the NRAO calibrated measurement set comes as one 146 GB tar, and there is not enough
disk for the tar plus its unpacked copy. The tar never touches the disk.

- Several HTTP Range connections fetch consecutive chunks at once (faster than one connection).
- A failed chunk is retried (timeouts, resets) without losing the stream.
- Progress is saved after every unpacked file (in <dest>/.stream_untar_state.json). If the whole
  program stops, running the same command again resumes at the start of the last unfinished file.
- On an uninterrupted run from the start, the SHA1 of the whole tar is computed and checked.

Usage (standard library only):
    python3 scripts/stream_untar.py URL DEST_DIR [--sha1 EXPECTED] [--workers 6] [--chunk-mb 64]
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import sys
import tarfile
import threading
import time
import urllib.request

UA = {"User-Agent": "stream_untar/1.0"}


def total_size(url: str) -> int:
    req = urllib.request.Request(url, method="HEAD", headers=UA)
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers["Content-Length"])


def fetch(url: str, start: int, end: int, tries: int = 60) -> bytes:
    """Bytes [start, end) with retries; resumes partial chunks."""
    buf = bytearray()
    delay = 5
    for attempt in range(tries):
        pos = start + len(buf)
        if pos >= end:
            return bytes(buf)
        req = urllib.request.Request(url, headers={**UA, "Range": f"bytes={pos}-{end - 1}"})
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                if r.status != 206:
                    raise IOError(f"server ignored the Range request (HTTP {r.status})")
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    buf += b
            if start + len(buf) >= end:
                return bytes(buf)
        except Exception as e:                                  # noqa: BLE001
            print(f"\n    chunk @{start / 1e9:.2f} GB: {e} - retry {attempt + 1} in {delay} s", flush=True)
            time.sleep(delay)
            delay = min(delay * 2, 120)
    raise IOError(f"chunk at byte {start} failed after {tries} tries")


class ParallelReader:
    """File-like object delivering the URL's bytes sequentially from `offset`, prefetched in parallel."""

    def __init__(self, url, offset, size, workers, chunk, hasher=None):
        self.url, self.pos, self.size, self.chunk = url, offset, size, chunk
        self.pool = cf.ThreadPoolExecutor(max_workers=workers)
        self.window = workers * 2
        self.next_start = offset
        self.queue: list[cf.Future] = []
        self.cur = b""
        self.cur_i = 0
        self.hasher = hasher
        self.t0, self.p0 = time.time(), offset
        self.last_print = 0.0
        self._fill()

    def _fill(self):
        while len(self.queue) < self.window and self.next_start < self.size:
            s, e = self.next_start, min(self.next_start + self.chunk, self.size)
            self.queue.append(self.pool.submit(fetch, self.url, s, e))
            self.next_start = e

    def read(self, n=-1):
        out = []
        need = n if n >= 0 else float("inf")
        while need > 0:
            if self.cur_i >= len(self.cur):
                if not self.queue:
                    break
                self.cur = self.queue.pop(0).result()
                self.cur_i = 0
                self._fill()
            take = self.cur[self.cur_i:self.cur_i + (len(self.cur) if need == float("inf") else int(need))]
            self.cur_i += len(take)
            need -= len(take)
            out.append(take)
        data = b"".join(out)
        self.pos += len(data)
        if self.hasher is not None:
            self.hasher.update(data)
        now = time.time()
        if now - self.last_print > 15:
            rate = (self.pos - self.p0) / max(now - self.t0, 1e-6)
            left = (self.size - self.pos) / max(rate, 1)
            print(f"\r    {self.pos / 1e9:7.1f} / {self.size / 1e9:.1f} GB  {rate / 1e6:5.1f} MB/s  "
                  f"~{left / 3600:.1f} h left   ", end="", flush=True)
            self.last_print = now
        return data

    def close(self):
        self.pool.shutdown(wait=False, cancel_futures=True)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("url")
    ap.add_argument("dest")
    ap.add_argument("--sha1", help="expected SHA1 of the whole tar (checked on an uninterrupted run)")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--chunk-mb", type=int, default=64)
    a = ap.parse_args()
    os.makedirs(a.dest, exist_ok=True)
    state_path = os.path.join(a.dest, ".stream_untar_state.json")
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}
    if state.get("url") != a.url:
        state = {"url": a.url, "offset": 0, "files": 0, "done": False}
    if state.get("done"):
        print("already complete")
        return 0
    size = total_size(a.url)
    start = state["offset"]
    hasher = hashlib.sha1() if start == 0 else None
    print(f"{size / 1e9:.1f} GB, starting at {start / 1e9:.2f} GB ({state['files']} files already unpacked), "
          f"{a.workers} connections x {a.chunk_mb} MB", flush=True)
    rd = ParallelReader(a.url, start, size, a.workers, a.chunk_mb << 20, hasher)
    try:
        with tarfile.open(fileobj=rd, mode="r|") as tf:
            for m in tf:
                tf.extract(m, a.dest, filter="data")
                state["files"] += 1
                state["offset"] = start + tf.offset        # start of the next header in the tar
                with open(state_path + ".tmp", "w") as fh:
                    json.dump(state, fh)
                os.replace(state_path + ".tmp", state_path)
                if m.size > 1e9:
                    print(f"\n    unpacked {m.name} ({m.size / 1e9:.1f} GB)", flush=True)
        if hasher is not None:                               # read the tar's trailing padding too
            while rd.read(1 << 20):
                pass
    finally:
        rd.close()
    state["done"] = True
    json.dump(state, open(state_path, "w"))
    print(f"\ndone: {state['files']} files in {a.dest}")
    if hasher is not None and a.sha1:
        ok = hasher.hexdigest() == a.sha1.lower()
        print(f"SHA1 {hasher.hexdigest()} {'matches' if ok else 'DOES NOT MATCH'} the expected value")
        return 0 if ok else 1
    if a.sha1:
        print("(SHA1 not checked: the run was resumed part-way)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
