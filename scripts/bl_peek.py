"""Read just the header of remote Breakthrough Listen filterbank files (no full download).

    python scripts/bl_peek.py URL [URL ...]

Fetches the first 64 kB of each file with an HTTP Range request, parses the SIGPROC header and
reports what the file contains: channels, sample time, band, bits, start time, pointing, length.
"""
from __future__ import annotations

import io
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.filterbank import parse_header  # noqa: E402


def sigproc_angle(v: float, hours: bool) -> str:
    sign = "-" if v < 0 else ""
    v = abs(v)
    d = int(v // 10000); m = int((v - d * 10000) // 100); s = v - d * 10000 - m * 100
    return f"{sign}{d:02d}:{m:02d}:{s:05.2f}"


def peek(url: str) -> None:
    req = urllib.request.Request(url, headers={"Range": "bytes=0-65535"})
    with urllib.request.urlopen(req, timeout=60) as r:
        head = r.read()
        total = r.headers.get("Content-Range", "").split("/")[-1]
    hdr, hl = parse_header(io.BytesIO(head))
    total = int(total) if total.isdigit() else None
    nbytes = hdr.get("nbits", 8) // 8 or 1
    print(os.path.basename(url))
    for k in ("source_name", "telescope_id", "nbits", "nifs", "nchans", "tsamp", "fch1", "foff", "tstart",
              "src_raj", "src_dej", "nbeams", "ibeam"):
        if k in hdr:
            v = hdr[k]
            if k == "src_raj":
                v = sigproc_angle(v, True)
            elif k == "src_dej":
                v = sigproc_angle(v, False)
            print(f"   {k:13s} {v}")
    if "fch1" in hdr and "foff" in hdr:
        f2 = hdr["fch1"] + hdr["foff"] * (hdr["nchans"] - 1)
        print(f"   band          {min(hdr['fch1'], f2):.1f} - {max(hdr['fch1'], f2):.1f} MHz, "
              f"channel {abs(hdr['foff']) * 1e3:.1f} kHz")
    if total:
        nsamp = (total - hl) // (hdr["nchans"] * nbytes * hdr.get("nifs", 1))
        print(f"   size          {total / 2**30:.2f} GiB, {nsamp} samples = {nsamp * hdr['tsamp']:.1f} s")
    print()


if __name__ == "__main__":
    for u in sys.argv[1:]:
        try:
            peek(u)
        except Exception as e:
            print(f"{u}\n   failed: {e}\n")
