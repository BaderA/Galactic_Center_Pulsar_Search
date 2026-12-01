"""Minimal PSRFITS search-mode reader (numpy only), aimed at Parkes UWL / Medusa files.

Reads the primary header and the SUBINT binary table, gives per-row access to DATA, DAT_FREQ,
DAT_WTS and OFFS_SUB, and decodes 1/2/4/8-bit samples.

Packing layouts (the Medusa files declare TDIM = (NCHAN, NPOL, NSBLK*NBITS/8), which is
ambiguous, so both are supported and `detect_layout` picks one from the data):
  "A" (PSRFITS standard): bits run time-major with channel fastest; one byte holds
      8/NBITS consecutive *channels* of the same time sample.
  "B": bytes form a (NSBLK*NBITS/8, NCHAN) array; one byte holds 8/NBITS consecutive
      *time samples* of the same channel.
Within a byte the first value is in the most significant bits (MSB first).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

BLOCK = 2880
_TSIZE = {"L": 1, "B": 1, "I": 2, "J": 4, "K": 8, "A": 1, "E": 4, "D": 8, "C": 8, "M": 16}
_TNP = {"B": ">u1", "I": ">i2", "J": ">i4", "K": ">i8", "E": ">f4", "D": ">f8"}


def _parse_header(fh) -> tuple[dict, int]:
    hdr, nbytes = {}, 0
    while True:
        block = fh.read(BLOCK)
        if len(block) < BLOCK:
            raise ValueError("truncated FITS header")
        nbytes += BLOCK
        for i in range(0, BLOCK, 80):
            card = block[i:i + 80].decode("ascii", "replace")
            key = card[:8].strip()
            if key == "END":
                return hdr, nbytes
            if card[8:10] == "= ":
                raw = card[10:].strip()
                if raw.startswith("'"):
                    v = raw[1:].split("'", 1)[0].strip()
                else:
                    v = raw.split("/", 1)[0].strip()
                    try:
                        v = int(v)
                    except ValueError:
                        try:
                            v = float(v.replace("D", "E"))
                        except ValueError:
                            v = {"T": True, "F": False}.get(v, v)
                hdr[key] = v


def _tform(tf: str):
    tf = tf.strip()
    i = 0
    while i < len(tf) and tf[i].isdigit():
        i += 1
    rep = int(tf[:i]) if i else 1
    code = tf[i]
    if code == "X":
        return rep, code, (rep + 7) // 8
    return rep, code, rep * _TSIZE[code]


@dataclass
class Column:
    name: str
    offset: int
    rep: int
    code: str
    nbytes: int


class SearchFile:
    """Open a PSRFITS search-mode file; rows are read lazily from disk."""

    def __init__(self, path: str):
        self.path = path
        self.fh = open(path, "rb")
        self.primary, n = _parse_header(self.fh)
        pos = n + self._data_size(self.primary)
        self.subint = None
        while True:
            self.fh.seek(pos)
            try:
                h, n = _parse_header(self.fh)
            except ValueError:
                break
            if str(h.get("EXTNAME", "")).strip() == "SUBINT":
                self.subint, self.data_start = h, pos + n
                break
            pos += n + self._data_size(h)
        if self.subint is None:
            raise ValueError(f"{path}: no SUBINT table")
        s = self.subint
        self.row_bytes = int(s["NAXIS1"])
        self.nrows = int(s["NAXIS2"])
        self.cols: dict[str, Column] = {}
        off = 0
        for k in range(1, int(s["TFIELDS"]) + 1):
            rep, code, nb = _tform(str(s[f"TFORM{k}"]))
            name = str(s[f"TTYPE{k}"]).strip()
            self.cols[name] = Column(name, off, rep, code, nb)
            off += nb
        self.nbits = int(s.get("NBITS", self.primary.get("NBITS", 8)))
        self.nchan = int(s["NCHAN"])
        self.npol = int(s.get("NPOL", 1))
        self.nsblk = int(s["NSBLK"])
        self.tbin = float(s["TBIN"])
        self.zero_off = float(s.get("ZERO_OFF", 0) or 0)

    @staticmethod
    def _data_size(h: dict) -> int:
        naxis = int(h.get("NAXIS", 0))
        if naxis == 0:
            return 0
        n = abs(int(h.get("BITPIX", 8))) // 8
        for i in range(1, naxis + 1):
            n *= int(h[f"NAXIS{i}"])
        n += int(h.get("PCOUNT", 0))
        return int(math.ceil(n / BLOCK) * BLOCK)

    # ---- row access ----
    def _col(self, row: int, name: str, count: int | None = None):
        c = self.cols[name]
        self.fh.seek(self.data_start + row * self.row_bytes + c.offset)
        raw = self.fh.read(c.nbytes)
        if c.code in _TNP:
            return np.frombuffer(raw, dtype=_TNP[c.code], count=count if count else -1)
        return raw

    def freqs(self, row: int = 0) -> np.ndarray:
        return self._col(row, "DAT_FREQ").astype(np.float64)

    def weights(self, row: int = 0) -> np.ndarray:
        return self._col(row, "DAT_WTS").astype(np.float32)

    def offs_sub(self, row: int) -> float:
        return float(self._col(row, "OFFS_SUB")[0])

    def tsubint(self, row: int = 0) -> float:
        return float(self._col(row, "TSUBINT")[0])

    def data_bytes(self, row: int) -> np.ndarray:
        c = self.cols["DATA"]
        self.fh.seek(self.data_start + row * self.row_bytes + c.offset)
        return np.frombuffer(self.fh.read(c.nbytes), dtype=np.uint8)

    def start_mjd(self) -> float:
        p = self.primary
        mjd = int(p["STT_IMJD"]) + (float(p["STT_SMJD"]) + float(p.get("STT_OFFS", 0.0))) / 86400.0
        # first sample of this file = OFFS_SUB(row 0) - TSUBINT/2 seconds after STT
        return mjd + (self.offs_sub(0) - self.tsubint(0) / 2) / 86400.0

    def close(self):
        self.fh.close()


# ---- decoding ----
def _lut(nbits: int) -> np.ndarray:
    per = 8 // nbits
    mask = (1 << nbits) - 1
    b = np.arange(256, dtype=np.uint16)[:, None]
    shifts = np.array([8 - nbits * (i + 1) for i in range(per)], dtype=np.uint16)[None, :]
    return ((b >> shifts) & mask).astype(np.uint8)  # (256, per), MSB first


_LUTS = {n: _lut(n) for n in (1, 2, 4)}


def decode_block(data: np.ndarray, nbits: int, nchan: int, t0: int, nt: int, layout: str) -> np.ndarray:
    """Decode samples [t0, t0+nt) of one row into a (nt, nchan) uint8 array (npol = 1)."""
    if nbits == 8:
        return data.reshape(-1, nchan)[t0:t0 + nt]
    per = 8 // nbits
    lut = _LUTS[nbits]
    if layout == "A":
        bpt = nchan // per                      # bytes per time sample
        blk = data[t0 * bpt:(t0 + nt) * bpt]
        return lut[blk].reshape(nt, nchan)
    if layout == "B":
        if t0 % per or nt % per:
            raise ValueError("layout B needs t0 and nt to be multiples of 8/nbits")
        blk = data.reshape(-1, nchan)[t0 // per:(t0 + nt) // per]      # (nt/per, nchan)
        return lut[blk].transpose(0, 2, 1).reshape(nt, nchan)
    raise ValueError(layout)


def detect_layout(sf: SearchFile, chan_bw_mhz: float, subband_mhz: float = 128.0, nt: int = 1024):
    """Pick layout A or B: the right one shows the receiver's sub-band pattern (period of
    subband_mhz / chan_bw channels) in the time-averaged bandpass."""
    data = sf.data_bytes(0)
    period = subband_mhz / abs(chan_bw_mhz)
    scores = {}
    for lay in ("A", "B"):
        x = decode_block(data, sf.nbits, sf.nchan, 0, nt, lay).astype(np.float32)
        bp = x.mean(0)
        bp = bp - np.convolve(bp, np.ones(int(4 * period)) / int(4 * period), mode="same")
        spec = np.abs(np.fft.rfft(bp - bp.mean()))
        k = sf.nchan / period
        ki = int(round(k))
        if not 2 < ki < spec.size - 3:
            scores[lay] = 0.0
            continue
        peak = spec[ki - 1:ki + 2].max()
        ref = np.median(spec[max(1, ki // 2):min(spec.size, ki * 2)])
        scores[lay] = float(peak / ref) if ref > 0 else 0.0
    best = max(scores, key=scores.get)
    return best, scores
