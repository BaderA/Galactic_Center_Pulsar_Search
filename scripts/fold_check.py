"""Dedisperse a filterbank at one DM and fold it over a small range of trial periods.

Used to verify the reduced Parkes data with a source of known period/DM (e.g. the Galactic
Center magnetar SGR J1745-2900, P ~ 3.76 s, DM ~ 1778, which lies ~4.5' from the Gm1260-0727
pointing), and later to check a candidate period from a search.

Usage (project root, numpy + matplotlib):
    python scripts/fold_check.py pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil \\
        --dm 1778 --period 3.7635 --dp 0.01 --fmin 2000
Prints the best trial and its S/N, and saves <fil>.fold_DM<dm>.png
"""
from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.filterbank import open_data  # noqa: E402

KDM = 4.148808e3  # s MHz^2 / (pc cm^-3)


def dedisperse(data: np.ndarray, hdr: dict, dm: float, fmin: float = 0.0, fmax: float = 1e9,
               chunk: int = 1 << 18) -> np.ndarray:
    """Incoherent dedispersion to the highest selected frequency. Returns float32 series."""
    nsamp, nchan = data.shape
    f = hdr["fch1"] + hdr["foff"] * np.arange(nchan)
    sel = np.nonzero((f >= fmin) & (f <= fmax))[0]
    if sel.size == 0:
        raise ValueError("no channels in the selected band")
    fref = f[sel].max()
    delay = np.rint(KDM * dm * (f[sel] ** -2 - fref ** -2) / hdr["tsamp"]).astype(np.int64)
    dmax = int(delay.max())
    nout = nsamp - dmax
    if nout <= 0:
        raise ValueError("data shorter than the dispersion sweep")
    out = np.zeros(nout, np.float32)
    for s in range(0, nout, chunk):
        L = min(chunk, nout - s)
        block = np.asarray(data[s:s + L + dmax, sel[0]:sel[-1] + 1], dtype=np.float32) - 128.0
        for j, (c, d) in enumerate(zip(sel - sel[0], delay)):
            out[s:s + L] += block[d:d + L, c]
    return out


def highpass(ts: np.ndarray, win: int) -> np.ndarray:
    if win < 3:
        return ts - ts.mean()
    k = np.ones(win, np.float32) / win
    return ts - np.convolve(ts, k, mode="same")


def fold(ts: np.ndarray, tsamp: float, period: float, nbins: int) -> np.ndarray:
    ph = ((np.arange(ts.size) * tsamp) / period) % 1.0
    b = np.minimum((ph * nbins).astype(np.int64), nbins - 1)
    s = np.bincount(b, weights=ts, minlength=nbins)
    n = np.bincount(b, minlength=nbins)
    return s / np.maximum(n, 1), n


def profile_snr(prof: np.ndarray, counts: np.ndarray, sigma_ts: float) -> tuple[float, int]:
    """Best boxcar S/N over widths 1..nbins/4 (circular)."""
    nb = prof.size
    best, bw = -np.inf, 1
    mean = prof.mean()
    sig_bin = sigma_ts / np.sqrt(np.maximum(counts.mean(), 1))
    ext = np.concatenate([prof, prof]) - mean
    cs = np.concatenate([[0.0], np.cumsum(ext)])
    for w in range(1, max(2, nb // 4) + 1):
        sums = cs[w:w + nb] - cs[:nb]
        v = sums.max() / (sig_bin * math.sqrt(w))
        if v > best:
            best, bw = v, w
    return float(best), bw


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fil")
    ap.add_argument("--dm", type=float, required=True)
    ap.add_argument("--period", type=float, required=True, help="seconds")
    ap.add_argument("--dp", type=float, default=0.0, help="search +-dp around the period")
    ap.add_argument("--ntrial", type=int, default=201)
    ap.add_argument("--nbins", type=int, default=64)
    ap.add_argument("--fmin", type=float, default=0.0)
    ap.add_argument("--fmax", type=float, default=1e9)
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--ncontrol", type=int, default=40,
                    help="control folds at unrelated periods to calibrate the S/N (0 = off)")
    a = ap.parse_args()

    hdr, data = open_data(a.fil)
    ts = dedisperse(data, hdr, a.dm, a.fmin, a.fmax)
    ts = highpass(ts, int(round(3 * a.period / hdr["tsamp"])))
    clipv = 6 * np.std(ts)
    ts = np.clip(ts, -clipv, clipv)
    sig = float(1.4826 * np.median(np.abs(ts - np.median(ts))))
    periods = np.linspace(a.period - a.dp, a.period + a.dp, a.ntrial) if a.dp > 0 else np.array([a.period])
    best = None
    for p in periods:
        prof, cnt = fold(ts, hdr["tsamp"], p, a.nbins)
        snr, w = profile_snr(prof, cnt, sig)
        if best is None or snr > best[0]:
            best = (snr, p, w, prof)
    snr, p, w, prof = best

    # Calibration: the same search at unrelated periods. Slow baseline drifts and
    # interference make the formal S/N too high, especially for periods of seconds,
    # so the candidate is judged against what wrong periods give on the same data.
    ctrl = []
    if a.ncontrol > 0:
        rng = np.random.default_rng(12345)
        bad = [1, 2, 0.5, 1.5, 2 / 3, 4 / 3, 0.75, 3, 1 / 3]
        frac = a.dp / a.period if a.dp > 0 else 0.0
        while len(ctrl) < a.ncontrol:
            pc = a.period * math.exp(rng.uniform(math.log(0.6), math.log(1.6)))
            if any(abs(pc / a.period - r) < 0.03 * r for r in bad):
                continue
            trials = np.linspace(pc * (1 - frac), pc * (1 + frac), periods.size) if frac else [pc]
            ctrl.append(max(profile_snr(*fold(ts, hdr["tsamp"], q, a.nbins), sig)[0] for q in trials))
        ctrl = np.array(ctrl)
    # trials penalty: what S/N would pure noise reach with this many periods?
    print(f"data {data.shape[0] * hdr['tsamp'] / 60:.1f} min, {data.shape[1]} channels, "
          f"band used {max(a.fmin, hdr['fch1'] + hdr['foff'] * (data.shape[1] - 1)):.0f}-"
          f"{min(a.fmax, hdr['fch1']):.0f} MHz")
    print(f"best: P = {p:.6f} s at DM {a.dm}: S/N = {snr:.1f} (boxcar {w}/{a.nbins} bins) over {periods.size} trials")
    if len(ctrl):
        nabove = int((ctrl >= snr).sum())
        z = (snr - ctrl.mean()) / max(ctrl.std(), 1e-9)
        print(f"controls ({len(ctrl)} unrelated periods, same search): S/N median {np.median(ctrl):.1f}, "
              f"90% {np.percentile(ctrl, 90):.1f}, max {ctrl.max():.1f}")
        print(f"calibrated: {nabove}/{len(ctrl)} controls reach this S/N; "
              f"{z:+.1f} sigma above the controls -> "
              + ("NOT significant" if nabove > 0 or z < 5 else "stands out, worth a closer look"))
    if not a.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 3.4), dpi=140)
        ph = (np.arange(2 * a.nbins) + 0.5) / a.nbins
        ax.plot(ph, np.concatenate([prof, prof]) / sig * np.sqrt(cnt.mean()), color="#257de0", lw=1.8)
        ax.set_xlabel("pulse phase")
        ax.set_ylabel("S/N per bin")
        ax.set_title(f"DM {a.dm}, P {p:.6f} s: S/N {snr:.1f}", loc="left", fontsize=10)
        fig.tight_layout()
        out = f"{a.fil}.fold_DM{a.dm:g}.png"
        fig.savefig(out)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
