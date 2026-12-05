"""SIGPROC filterbank (.fil) writing and reading, 8-bit, single IF (what PRESTO reads)."""
from __future__ import annotations

import os
import struct

import numpy as np


def _s(key: str) -> bytes:
    b = key.encode()
    return struct.pack("<i", len(b)) + b


def _hms_to_sigproc(ra: str) -> float:
    h, m, s = ra.split(":")
    return float(f"{int(h):02d}{int(m):02d}{float(s):07.4f}")


def _dms_to_sigproc(dec: str) -> float:
    sign = -1 if dec.strip().startswith("-") else 1
    d, m, s = dec.strip().lstrip("+-").split(":")
    return sign * float(f"{int(d):02d}{int(m):02d}{float(s):07.4f}")


def write_header(path: str, *, source: str, ra: str, dec: str, tstart_mjd: float, tsamp: float,
                 fch1: float, foff: float, nchans: int, rawfile: str = "", telescope_id: int = 4) -> int:
    """Create the file with a header; returns the header length in bytes."""
    h = _s("HEADER_START")
    for k, v in (("rawdatafile", rawfile), ("source_name", source)):
        h += _s(k) + _s(v)
    for k, v in (("telescope_id", telescope_id), ("machine_id", 0), ("data_type", 1), ("barycentric", 0),
                 ("nbits", 8), ("nifs", 1), ("nchans", nchans)):
        h += _s(k) + struct.pack("<i", v)
    for k, v in (("src_raj", _hms_to_sigproc(ra)), ("src_dej", _dms_to_sigproc(dec)), ("tstart", tstart_mjd),
                 ("tsamp", tsamp), ("fch1", fch1), ("foff", foff), ("az_start", 0.0), ("za_start", 0.0)):
        h += _s(k) + struct.pack("<d", v)
    h += _s("HEADER_END")
    with open(path, "wb") as fh:
        fh.write(h)
    return len(h)


_INTS = {"telescope_id", "machine_id", "data_type", "barycentric", "pulsarcentric", "nbits", "nifs",
         "nchans", "nbeams", "ibeam", "nsamples", "nbins", "npuls"}
_STRS = {"rawdatafile", "source_name"}


def parse_header(fh) -> tuple[dict, int]:
    """Parse a SIGPROC header from an open binary file object (any SIGPROC writer, incl. Breakthrough
    Listen's). Returns (header dict, header length in bytes)."""
    hdr = {}
    start = fh.tell()

    def rs():
        n = struct.unpack("<i", fh.read(4))[0]
        if not 0 <= n < 1000:
            raise ValueError("corrupt SIGPROC header")
        return fh.read(n).decode()
    if rs() != "HEADER_START":
        raise ValueError("not a SIGPROC file")
    while True:
        k = rs()
        if k == "HEADER_END":
            return hdr, fh.tell() - start
        if k in _INTS:
            hdr[k] = struct.unpack("<i", fh.read(4))[0]
        elif k in _STRS:
            hdr[k] = rs()
        else:
            hdr[k] = struct.unpack("<d", fh.read(8))[0]


def read_header(path: str) -> tuple[dict, int]:
    with open(path, "rb") as fh:
        return parse_header(fh)


DTYPES = {8: np.uint8, 16: np.uint16, 32: np.float32}


def open_data(path: str):
    """Memory-map the data as (nsamples, nchans) (channel 0 = fch1); uint8, uint16 or float32 by nbits."""
    hdr, hl = read_header(path)
    dt = np.dtype(DTYPES[hdr.get("nbits", 8)])
    nifs = hdr.get("nifs", 1)
    if nifs != 1:
        raise ValueError(f"{nifs} IFs/polarizations; only total intensity (nifs=1) is supported")
    n = (os.path.getsize(path) - hl) // (hdr["nchans"] * dt.itemsize)
    return hdr, np.memmap(path, dtype=dt, mode="r", offset=hl, shape=(n, hdr["nchans"]))
