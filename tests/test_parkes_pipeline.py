"""Offline end-to-end test of the Parkes reduction (no download).  Run: python tests/test_parkes_pipeline.py

Fake UWL-like PSRFITS files (704-4032 MHz, 1664 x 2 MHz channels = 26 sub-bands of 128 MHz with
visible edges, 64 us, 2-bit, two consecutive files) containing a dispersed pulsar
(P = 0.0731 s, DM = 50). For both packing layouts A and B the test checks that:
  * the automatic layout check picks the right layout,
  * the two files join without a gap,
  * folding the reduced output finds the pulsar (high S/N at the right P and DM),
  * the same fold at DM 0 (no dedispersion) gives a much lower S/N.
"""
import json
import os
import struct
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import parkes_stream_reduce as R  # noqa: E402
import fold_check as F  # noqa: E402
from pulsar_search.filterbank import open_data  # noqa: E402

NCHAN, NSBLK, TBIN, NROWS = 1664, 1024, 64e-6, 16
F0, BW = 704.0, 3328.0
P, DM, AMP = 0.0731, 50.0, 0.035


def card(k, v, comment=""):
    if isinstance(v, bool):
        s = f"{k:<8}= {('T' if v else 'F'):>20}"
    elif isinstance(v, int):
        s = f"{k:<8}= {v:>20d}"
    elif isinstance(v, float):
        s = f"{k:<8}= {v:>20.12G}"
    else:
        s = f"{k:<8}= {repr(str(v)).replace(chr(34), chr(39)):<20}"
    return (s + (" / " + comment if comment else "")).ljust(80)[:80]


def hdr_block(cards):
    t = "".join(cards) + "END".ljust(80)
    return (t + " " * (-len(t) % 2880)).encode("ascii")


def pack(v, layout):
    if layout == "A":
        g = v.reshape(-1, 4)
    else:
        nt, nc = v.shape
        g = v.reshape(nt // 4, 4, nc).transpose(0, 2, 1).reshape(-1, 4)
    return ((g[:, 0] << 6) | (g[:, 1] << 4) | (g[:, 2] << 2) | g[:, 3]).astype(np.uint8)


def make_file(path, layout, file_index, rng):
    freqs = F0 + (np.arange(NCHAN) + 0.5) * BW / NCHAN
    # bandpass offset with dips at every 128 MHz sub-band edge
    pos = (np.arange(NCHAN) % 64) / 63.0
    bp_off = 0.5 * (1 - np.exp(-((pos - 0.0) / 0.06) ** 2) - np.exp(-((pos - 1.0) / 0.06) ** 2))
    delays = 4.148808e3 * DM * (freqs ** -2 - freqs.max() ** -2)
    rows = []
    t_file0 = file_index * NROWS * NSBLK * TBIN
    for r in range(NROWS):
        t = t_file0 + (r * NSBLK + np.arange(NSBLK)) * TBIN
        ph = ((t[:, None] - delays[None, :]) / P) % 1.0
        pulse = AMP * np.exp(-0.5 * (np.minimum(ph, 1 - ph) / 0.012) ** 2)
        x = rng.standard_normal((NSBLK, NCHAN)).astype(np.float32) + bp_off[None, :] + pulse
        v = np.digitize(x, [-0.98, 0.0, 0.98]).astype(np.uint8)
        rows.append(pack(v, layout))
    nbytes = rows[0].size
    cols = [("TSUBINT", "1D", None), ("OFFS_SUB", "1D", None), ("DAT_FREQ", f"{NCHAN}D", None),
            ("DAT_WTS", f"{NCHAN}E", None), ("DAT_OFFS", f"{NCHAN}E", None), ("DAT_SCL", f"{NCHAN}E", None),
            ("DATA", f"{nbytes}B", f"({NCHAN},1,{NSBLK // 4})")]
    rowlen = 8 + 8 + 8 * NCHAN + 4 * NCHAN * 3 + nbytes
    prim = hdr_block([card("SIMPLE", True), card("BITPIX", 8), card("NAXIS", 0), card("EXTEND", True),
                      card("OBS_MODE", "SEARCH"), card("STT_IMJD", 58563), card("STT_SMJD", 59802),
                      card("STT_OFFS", 0.25), card("SRC_NAME", "FAKE")])
    hist_rows = 1
    hist = hdr_block([card("XTENSION", "BINTABLE"), card("BITPIX", 8), card("NAXIS", 2), card("NAXIS1", 8),
                      card("NAXIS2", hist_rows), card("PCOUNT", 0), card("GCOUNT", 1), card("TFIELDS", 1),
                      card("TTYPE1", "DATE_PRO"), card("TFORM1", "8A"), card("EXTNAME", "HISTORY")])
    hist_data = b"20190321" + b"\0" * (2880 - 8)
    sc = [card("XTENSION", "BINTABLE"), card("BITPIX", 8), card("NAXIS", 2), card("NAXIS1", rowlen),
          card("NAXIS2", NROWS), card("PCOUNT", 0), card("GCOUNT", 1), card("TFIELDS", len(cols))]
    for i, (n, fmt, dim) in enumerate(cols, 1):
        sc += [card(f"TTYPE{i}", n), card(f"TFORM{i}", fmt)] + ([card(f"TDIM{i}", dim)] if dim else [])
    sc += [card("EXTNAME", "SUBINT"), card("NBITS", 2), card("NCHAN", NCHAN), card("NPOL", 1),
           card("NSBLK", NSBLK), card("TBIN", TBIN), card("CHAN_BW", BW / NCHAN), card("NSUBOFFS", file_index * NROWS)]
    with open(path, "wb") as fh:
        fh.write(prim + hist + hist_data + hdr_block(sc))
        tsub = NSBLK * TBIN
        n = 0
        for r, data in enumerate(rows):
            offs = (file_index * NROWS + r + 0.5) * tsub
            b = struct.pack(">d", tsub) + struct.pack(">d", offs) + freqs.astype(">f8").tobytes() + \
                np.ones(NCHAN, ">f4").tobytes() + np.zeros(NCHAN, ">f4").tobytes() + np.ones(NCHAN, ">f4").tobytes() + \
                data.tobytes()
            fh.write(b)
            n += len(b)
        fh.write(b"\0" * (-n % 2880))


def run(layout):
    rng = np.random.default_rng(7 if layout == "A" else 8)
    with tempfile.TemporaryDirectory() as tmp:
        paths = [os.path.join(tmp, f"fake_{layout}_{i}.sf") for i in range(2)]
        for i, p in enumerate(paths):
            make_file(p, layout, i, rng)
        out = os.path.join(tmp, "out.fil")
        state = {"done": []}
        logs = []
        stats = [R.reduce_file(p, out, state, 64, 4, None if i == 0 else state.get("layout"), logs.append)
                 for i, p in enumerate(paths)]
        hdr, data = open_data(out)
        ok_layout = state["layout"] == layout
        ok_gap = stats[1]["gap_samples"] == 0 and data.shape[0] == 2 * NROWS * NSBLK // 4
        ts = F.highpass(F.dedisperse(data, hdr, DM), int(3 * P / hdr["tsamp"]))
        sig = float(1.4826 * np.median(np.abs(ts - np.median(ts))))
        snr_right, _ = F.profile_snr(*F.fold(ts, hdr["tsamp"], P, 64), sig)
        ts2 = F.highpass(F.dedisperse(data, hdr, 0.0), int(3 * P / hdr["tsamp"]))
        sig2 = float(1.4826 * np.median(np.abs(ts2 - np.median(ts2))))
        snr_wrong, _ = F.profile_snr(*F.fold(ts2, hdr["tsamp"], P, 64), sig2)
        ok_snr = snr_right > 15 and snr_right > 2.5 * snr_wrong
        print(f"layout {layout}: {logs[0].strip()}")
        print(f"  detected layout {state['layout']} [{'PASS' if ok_layout else 'FAIL'}]; "
              f"gap {stats[1]['gap_samples']}, samples {data.shape[0]} [{'PASS' if ok_gap else 'FAIL'}]; "
              f"fold S/N {snr_right:.1f} at true DM vs {snr_wrong:.1f} at wrong DM [{'PASS' if ok_snr else 'FAIL'}]; "
              f"clipped {stats[0]['clipped_frac']:.3%}")
        return ok_layout and ok_gap and ok_snr


if __name__ == "__main__":
    ok = all([run("A"), run("B")])
    print("ALL PASS" if ok else "SOME FAILED")
    sys.exit(0 if ok else 1)
