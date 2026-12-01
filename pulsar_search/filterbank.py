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


def read_header(path: str) -> tuple[dict, int]:
    hdr = {}
    with open(path, "rb") as fh:
        def rs():
            n = struct.unpack("<i", fh.read(4))[0]
            return fh.read(n).decode()
        if rs() != "HEADER_START":
            raise ValueError("not a SIGPROC file")
        ints = {"telescope_id", "machine_id", "data_type", "barycentric", "nbits", "nifs", "nchans"}
        strs = {"rawdatafile", "source_name"}
        while True:
            k = rs()
            if k == "HEADER_END":
                return hdr, fh.tell()
            if k in ints:
                hdr[k] = struct.unpack("<i", fh.read(4))[0]
            elif k in strs:
                hdr[k] = rs()
            else:
                hdr[k] = struct.unpack("<d", fh.read(8))[0]


def open_data(path: str):
    """Memory-map the data as (nsamples, nchans) uint8 (channel 0 = fch1)."""
    hdr, hl = read_header(path)
    n = (os.path.getsize(path) - hl) // hdr["nchans"]
    return hdr, np.memmap(path, dtype=np.uint8, mode="r", offset=hl, shape=(n, hdr["nchans"]))
