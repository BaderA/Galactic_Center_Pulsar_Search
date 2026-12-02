"""Smallest pulsed flux density at T2b that the Parkes Gm1260-0727 search could detect.

Radiometer equation, evaluated channel by channel across the searched band and combined:
    S/N_i = S(nu_i) * G * g(nu_i) * sqrt(npol * dnu * T_obs) / Tsys * sqrt((P - W_i) / W_i)
    S/N   = sqrt(sum_i S/N_i^2)
with
  S(nu) = S_3GHz * (nu / 3 GHz)^alpha                   (T2b-like spectrum, alpha -1.14)
  g(nu) = exp(-4 ln2 (offset / FWHM(nu))^2)             (T2b is 1.4' from the pointing)
  W_i   = sqrt(W_int^2 + tau(nu)^2 + t_DMchan(nu)^2 + t_samp^2)
  tau   = tau_1GHz * (nu / 1 GHz)^-3.8                  (scattering; GC magnetar: 1.3 s at 1 GHz)
The detection threshold is an IDEAL folded S/N: the injection test recovered planted pulsars of
ideal S/N 15 at search sigma ~7.5-13, so ~11 is needed to clear the sigma-6 folding cut.

Outputs a table (and a PNG with --plot) of S_min at 3 GHz vs period for several cases, compared
with T2b's expected 3 GHz flux (~0.36 mJy). Tsys toward the Galactic Center is uncertain
(receiver ~20-25 K plus bright extended emission from the Sgr A complex in the beam), so two
values are shown.

    python scripts/flux_limit.py            (numpy only; runs on Windows or in WSL)
"""
from __future__ import annotations

import argparse
import math

import numpy as np

K_DM_MS = 4.148808e6  # ms MHz^2 / (pc cm^-3)


def smin_mjy(period_ms: float, *, duty: float, dm: float, tau1_s: float, tsys: float,
             snr_min: float = 11.0, t_obs: float = 4800.0, gain: float = 0.7, npol: int = 2,
             offset_arcmin: float = 1.4, alpha: float = -1.14, fmin: float = 1953.0,
             fmax: float = 4031.0, chbw: float = 1.625, zap=((2400.0, 2483.0),),
             masked_frac: float = 0.15, tsamp_ms: float | None = None,
             scat_index: float = -3.8) -> float:
    nu = np.arange(fmax, fmin - 1e-6, -chbw)
    for lo, hi in zap:
        nu = nu[(nu < lo) | (nu > hi)]
    if tsamp_ms is None:  # what the search plan uses at this DM
        tsamp_ms = 0.256 if dm < 1017 else (0.512 if dm < 2034 else 1.024)
    fwhm = 14.1 * 1382.0 / nu                                  # arcmin, Parkes 64 m
    g = np.exp(-4 * math.log(2) * (offset_arcmin / fwhm) ** 2)
    w_int = duty * period_ms
    tau = tau1_s * 1e3 * (nu / 1000.0) ** scat_index
    t_dm = 2 * K_DM_MS * dm * chbw / nu ** 3
    w = np.sqrt(w_int ** 2 + tau ** 2 + t_dm ** 2 + tsamp_ms ** 2)
    ok = w < 0.5 * period_ms                                   # broader than half a turn: washed out
    if not ok.any():
        return float("inf")
    shape = (nu / 3000.0) ** alpha
    per_jy = shape[ok] * gain * g[ok] * np.sqrt(npol * chbw * 1e6 * t_obs * (1 - masked_frac)) / tsys \
        * np.sqrt((period_ms - w[ok]) / w[ok])
    snr_per_jy = math.sqrt(float((per_jy ** 2).sum()))
    return snr_min / snr_per_jy * 1e3


CASES = [  # label, DM, tau at 1 GHz (s)
    ("foreground (DM 500, no scattering)", 500.0, 0.0),
    ("GC, weak scattering (DM 1800, 0.1 s @1 GHz)", 1800.0, 0.1),
    ("GC, magnetar-like (DM 1800, 1.3 s @1 GHz)", 1800.0, 1.3),
]
SHORT = ["foreground", "GC weak scatter", "GC magnetar-like"]
PERIODS = [2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--duty", type=float, default=0.05)
    ap.add_argument("--tsys", type=float, nargs="+", default=[30.0, 80.0])
    ap.add_argument("--snr-min", type=float, default=11.0)
    ap.add_argument("--t-obs", type=float, default=4800.0)
    ap.add_argument("--t2b-mjy", type=float, default=0.36, help="T2b expected flux at 3 GHz")
    ap.add_argument("--plot", metavar="PNG")
    a = ap.parse_args()

    print(f"S_min at 3 GHz (uJy) for T2b's position; duty {a.duty:.0%}, ideal S/N {a.snr_min:g}, "
          f"{a.t_obs / 60:.0f} min. T2b expected ~{a.t2b_mjy * 1e3:.0f} uJy.")
    for lab, short in zip(CASES, SHORT):
        print(f"  {short:>18}: {lab[0]}")
    print()
    rows = {}
    for tsys in a.tsys:
        print(f"Tsys = {tsys:g} K")
        print(f"{'period (ms)':>12} " + " ".join(f"{c:>18}" for c in SHORT))
        for p in PERIODS:
            vals = [smin_mjy(p, duty=a.duty, dm=dm, tau1_s=t1, tsys=tsys, snr_min=a.snr_min, t_obs=a.t_obs)
                    for _, dm, t1 in CASES]
            rows[(tsys, p)] = vals
            print(f"{p:12g} " + " ".join(f"{v * 1e3:18.0f}" if math.isfinite(v) else f"{'washed out':>18}"
                                          for v in vals))
        print()
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=130)
        colors = ["#2a78d6", "#e08a1e", "#c23a5e"]
        for (label, dm, t1), col in zip(CASES, colors):
            for tsys, ls in zip(a.tsys, ["-", "--"]):
                y = [rows[(tsys, p)][CASES.index((label, dm, t1))] * 1e3 for p in PERIODS]
                ax.plot(PERIODS, y, ls, color=col, lw=2, label=f"{label} (Tsys {tsys:g} K)")
        ax.axhline(a.t2b_mjy * 1e3, color="#444", lw=1.2)
        ax.text(PERIODS[0], a.t2b_mjy * 1e3 * 1.08, "T2b total flux (~0.36 mJy at 3 GHz)", fontsize=8, color="#444")
        ax.set(xscale="log", yscale="log", xlabel="pulse period (ms)", ylabel="minimum detectable flux at 3 GHz (uJy)",
               title="Parkes Gm1260-0727 search: sensitivity at T2b")
        ax.grid(True, which="both", alpha=0.25)
        ax.legend(fontsize=6.5, loc="upper right")
        fig.tight_layout()
        fig.savefig(a.plot)
        print(f"wrote {a.plot}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
