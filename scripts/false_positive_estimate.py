"""How many background galaxies should pass our pulsar-candidate cuts by chance?

Three ingredients:
 1. Sky density of radio sources vs flux at ~1.4 GHz, a power law anchored on two surveys:
      FIRST: 946,432 sources over 10,575 deg^2 above ~1 mJy  -> ~89.5 per deg^2
      NVSS : ~1.8 million over 33,884 deg^2, 50% complete at 2.5, 99% at 3.5 mJy
             -> ~53 per deg^2 above ~2.8 mJy
    giving N(>S) = 89.5 * (S / 1 mJy)^-0.51 per deg^2, extended (with caution) below 1 mJy.
 2. Our real sensitivity: fake point sources are injected into the actual MeerKAT cutout
    (results/cutout_StokesI.fits) and the unchanged pipeline is run; the recovered fraction
    vs flux gives the effective search area A_eff(S). Recovery means: found within 2", local
    S/N >= the pipeline threshold, and compactness < MAX_COMPACTNESS.
 3. Spectral index: background galaxies have alpha ~ -0.75 with a modest steep tail. Our
    measured alpha = true alpha + measurement error, with the error-vs-S/N relation taken
    from the real detections in results/candidates.csv. A galaxy passes tier 2 if measured
    alpha <= -1.0, tier 1 if alpha + 2*err <= -1.0.

Usage (project root, numpy only; ~2-3 minutes):
    python scripts/false_positive_estimate.py            # default 40 injection rounds
    python scripts/false_positive_estimate.py --rounds 80 --seed 2
    python scripts/false_positive_estimate.py --alpha-err-scale 2 --counts-scale 1.5 --frac-compact 1  # pessimistic
Writes results/false_positive_estimate.json and prints a summary.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search import config  # noqa: E402
from pulsar_search.fits_io import FitsImage, open_image  # noqa: E402
from pulsar_search.sources import find_compact_sources  # noqa: E402

# ---- 1. source counts (per deg^2), see docstring ----
N1, SLOPE = 89.5, 0.51
FRAC_COMPACT = 0.8          # fraction of mJy galaxies unresolved at 4" (0.7-0.9 plausible)


def n_greater(s_mjy):
    return N1 * np.power(s_mjy, -SLOPE)


# ---- 3. intrinsic spectral-index model for background galaxies ----
# Steep-spectrum majority (median ~-0.75, interquartile ~0.25), a flat/inverted minority, and
# an ultra-steep tail tuned so ~5% have alpha < -1.2 (LOFAR Lockman Hole: 4.9%).
ALPHA_MIX = [  # (weight, mean, sigma)
    (0.82, -0.78, 0.17),
    (0.12, -0.25, 0.30),
    (0.06, -1.25, 0.20),
]


def sample_alpha(rng, n):
    w = np.array([m[0] for m in ALPHA_MIX])
    comp = rng.choice(len(ALPHA_MIX), size=n, p=w / w.sum())
    mu = np.array([m[1] for m in ALPHA_MIX])[comp]
    sd = np.array([m[2] for m in ALPHA_MIX])[comp]
    return rng.normal(mu, sd)


def alpha_error_model():
    """Fit sigma_alpha = a / snr^b to real detections that have a spectral index."""
    rows = list(csv.DictReader(open(os.path.join(ROOT, "results", "candidates.csv"))))
    snr, err = [], []
    for r in rows:
        try:
            s, e = float(r["snr"]), float(r["alpha_err"])
        except ValueError:
            continue
        if math.isfinite(s) and math.isfinite(e) and e > 0 and s > 0:
            snr.append(s)
            err.append(e)
    snr, err = np.array(snr), np.array(err)
    if snr.size < 5:
        return (2.0, 1.0), snr.size
    b, loga = np.polyfit(np.log(snr), np.log(err), 1)
    return (math.exp(loga), -b), snr.size


def inject_round(base: np.ndarray, hdr: dict, rng, n_inj: int, fwhm_pix: float, avoid_xy, margin: int):
    ny, nx = base.shape
    sig = fwhm_pix / 2.3548
    img = base.copy()
    pos, flux = [], []
    tries = 0
    while len(pos) < n_inj and tries < 5000:
        tries += 1
        x, y = rng.uniform(margin, nx - margin), rng.uniform(margin, ny - margin)
        if not np.isfinite(base[int(y), int(x)]):
            continue
        if any((x - ax) ** 2 + (y - ay) ** 2 < (5 * fwhm_pix) ** 2 for ax, ay in avoid_xy):
            continue
        if any((x - px) ** 2 + (y - py) ** 2 < (8 * fwhm_pix) ** 2 for px, py in pos):
            continue
        pos.append((x, y))
        flux.append(10 ** rng.uniform(math.log10(0.1e-3), math.log10(30e-3)))  # 0.1-30 mJy
    r = int(4 * sig) + 1
    for (x, y), f in zip(pos, flux):
        xi, yi = int(round(x)), int(round(y))
        gy, gx = np.mgrid[yi - r:yi + r + 1, xi - r:xi + r + 1]
        img[yi - r:yi + r + 1, xi - r:xi + r + 1] += f * np.exp(-((gx - x) ** 2 + (gy - y) ** 2) / (2 * sig ** 2))
    found = find_compact_sources(FitsImage(hdr, img), snr_threshold=config.SNR_THRESHOLD)
    out = []
    for (x, y), f in zip(pos, flux):
        best = None
        for s in found:
            d = math.hypot(s.x - x, s.y - y) * float(hdr["_pix_arcsec"])
            if d <= 2.0 and (best is None or d < best[0]):
                best = (d, s)
        if best is None:
            out.append((f, False, float("nan")))
        else:
            s = best[1]
            ok = s.compactness < config.MAX_COMPACTNESS
            out.append((f, ok, s.snr))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rounds", type=int, default=40)
    ap.add_argument("--per-round", type=int, default=25)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--alpha-err-scale", type=float, default=1.0,
                    help="multiply the spectral-index errors (e.g. 2 for a pessimistic case)")
    ap.add_argument("--counts-scale", type=float, default=1.0,
                    help="multiply the galaxy sky density (e.g. 1.5 for a pessimistic case)")
    ap.add_argument("--frac-compact", type=float, default=FRAC_COMPACT)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    t0 = time.time()

    I = open_image(os.path.join(ROOT, "results", "cutout_StokesI.fits"))
    base = np.asarray(I.data, dtype=float)
    hdr = dict(I.header)
    pix = I.wcs.pixel_scale_deg * 3600
    hdr["_pix_arcsec"] = pix
    fwhm_pix = math.sqrt(float(hdr["BMAJ"]) * float(hdr["BMIN"])) * 3600 / pix
    real = find_compact_sources(I, snr_threshold=config.SNR_THRESHOLD)
    avoid = [(s.x, s.y) for s in real]
    margin = int(3 * fwhm_pix) + 3
    ny, nx = base.shape
    area_deg2 = (nx - 2 * margin) * (ny - 2 * margin) * (pix / 3600) ** 2
    print(f"cutout {nx}x{ny} px, usable area {area_deg2 * 3600:.1f} arcmin^2, {len(real)} real sources masked")

    results = []
    for k in range(args.rounds):
        results += inject_round(base, hdr, rng, args.per_round, fwhm_pix, avoid, margin)
        if (k + 1) % 10 == 0:
            print(f"  round {k + 1}/{args.rounds}  ({time.time() - t0:.0f}s)")
    f = np.array([r[0] for r in results]) * 1e3
    ok = np.array([r[1] for r in results])
    snr = np.array([r[2] for r in results])

    # recovery fraction in log-flux bins
    edges = np.logspace(math.log10(0.1), math.log10(30), 16)
    centers = np.sqrt(edges[1:] * edges[:-1])
    frac = np.array([ok[(f >= a) & (f < b)].mean() if ((f >= a) & (f < b)).any() else 0.0
                     for a, b in zip(edges[:-1], edges[1:])])
    # median S/N of recovered sources per bin (for the alpha error)
    med_snr = np.array([np.nanmedian(snr[(f >= a) & (f < b) & ok]) if ((f >= a) & (f < b) & ok).any() else np.nan
                        for a, b in zip(edges[:-1], edges[1:])])

    (a_err, b_err), n_fit = alpha_error_model()
    print(f"alpha error model: sigma_alpha = {a_err:.2f} / snr^{b_err:.2f}  (fit to {n_fit} real detections)")

    # expected number of background galaxies in each flux bin that pass each cut
    exp_det = exp_t2 = exp_t1 = 0.0
    rows = []
    rng2 = np.random.default_rng(99)
    for (a, b), fr, ms in zip(zip(edges[:-1], edges[1:]), frac, med_snr):
        n_bin = (n_greater(a) - n_greater(b)) * area_deg2 * args.frac_compact * args.counts_scale
        detected = n_bin * fr
        if detected <= 0 or not math.isfinite(ms):
            rows.append(dict(flux_lo=a, flux_hi=b, recov=fr, n_sky=n_bin, n_det=0, p_t2=0, p_t1=0))
            continue
        alpha_true = sample_alpha(rng2, 20000)
        sig = args.alpha_err_scale * a_err / ms ** b_err
        alpha_meas = alpha_true + rng2.normal(0, sig, alpha_true.size)
        p_t2 = float(np.mean(alpha_meas <= config.STEEP_ALPHA))
        p_t1 = float(np.mean(alpha_meas + 2 * sig <= config.STEEP_ALPHA))
        exp_det += detected
        exp_t2 += detected * p_t2
        exp_t1 += detected * p_t1
        rows.append(dict(flux_lo=a, flux_hi=b, recov=fr, n_sky=n_bin, n_det=detected, p_t2=p_t2, p_t1=p_t1))

    print("\nflux bin (mJy)   recovered  galaxies in field  detected  P(alpha<=-1)  P(tier1)")
    for r in rows:
        print(f"  {r['flux_lo']:6.2f}-{r['flux_hi']:6.2f}   {r['recov']:6.2f}     {r['n_sky']:8.2f}      "
              f"{r['n_det']:6.2f}     {r['p_t2']:6.3f}     {r['p_t1']:6.3f}")
    observed_t12 = sum(1 for r in csv.DictReader(open(os.path.join(ROOT, "results", "candidates.csv")))
                       if r["tier"] in ("1", "2"))
    print(f"\nExpected background galaxies detected as compact sources : {exp_det:.1f}")
    print(f"  ... passing the steep cut (tier 1 or 2)                  : {exp_t2:.2f}")
    print(f"  ... passing tier 1 (confidently steep)                   : {exp_t1:.2f}")
    print(f"Observed tier 1+2 candidates                               : {observed_t12}")
    out = dict(settings=vars(args), area_arcmin2=area_deg2 * 3600, n_injected=int(f.size), alpha_err_model=[a_err, b_err],
               counts_model=dict(N1_per_deg2=N1, slope=SLOPE, frac_compact=FRAC_COMPACT),
               bins=rows, expected_detected=exp_det, expected_tier12=exp_t2, expected_tier1=exp_t1,
               observed_tier12=observed_t12, runtime_s=time.time() - t0)
    tag = "" if (args.alpha_err_scale, args.counts_scale, args.frac_compact) == (1.0, 1.0, FRAC_COMPACT) else "_pessimistic"
    with open(os.path.join(ROOT, "results", f"false_positive_estimate{tag}.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    print(f"Wrote results/false_positive_estimate{tag}.json")


if __name__ == "__main__":
    main()
