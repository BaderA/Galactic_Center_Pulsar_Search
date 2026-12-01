"""Is a candidate sitting on a radio filament? Images + a ridge (filament) detector.

For a candidate label (positions as in RESULTS.md) this script:
  * makes MeerKAT 1.28 GHz close-ups at 6', 2' and 40" across (results/env_<label>.png),
  * runs a Hessian "ridge" filter: after smoothing at scale s, the 2x2 matrix of second
    derivatives has eigenvalues l1 <= l2. A filament (bright line) gives l1 << 0 and l2 ~ 0;
    a point source gives l1 ~ l2 < 0. Ridge strength R = -l1 - |l2| (> 0 on line-like
    structure), anisotropy A = |l2| / |l1| (~0 for a line, ~1 for a point),
  * removes a beam-shaped point source at the candidate first (so the candidate itself
    does not bias the measurement), then measures on the residual image:
      - whether a significant line-like ridge passes within one beam (4") of the position,
      - the distance to the nearest significant ridge,
      - how much of the 4-30" surroundings is covered by ridges,
    each calibrated against 300 random positions in the same image (percentiles),
  * checks whether a filament points at the position from a consistent direction but fades
    out before reaching it (ALIGNED), which a nearest-ridge distance alone misses,
  * gives a verdict (ON / NEXT TO / ALIGNED / ISOLATED) and plots brightness profiles.
  Tested on synthetic images: tests/test_filament.py

Usage (project root, numpy + matplotlib):
    python scripts/inspect_environment.py T2b
    python scripts/inspect_environment.py T2b T2c T1
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.fits_io import open_image  # noqa: E402

LABELS = {
    "T1": (266.49017, -29.07383), "T2a": (266.39871, -29.04647), "T2b": (266.39246, -29.06022),
    "T2c": (266.34592, -29.03358), "T3a": (266.40187, -29.09536), "T3b": (266.33771, -28.91228),
    "T3c": (266.51300, -29.09408),
}


def gauss_smooth(img: np.ndarray, sigma_pix: float) -> np.ndarray:
    """FFT Gaussian smoothing (NaNs treated as 0 with normalisation)."""
    ny, nx = img.shape
    good = np.isfinite(img).astype(float)
    data = np.where(good > 0, img, 0.0)
    ky = np.fft.fftfreq(ny)[:, None]
    kx = np.fft.rfftfreq(nx)[None, :]
    g = np.exp(-2 * (math.pi * sigma_pix) ** 2 * (kx ** 2 + ky ** 2))
    num = np.fft.irfft2(np.fft.rfft2(data) * g, s=(ny, nx))
    den = np.fft.irfft2(np.fft.rfft2(good) * g, s=(ny, nx))
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def hessian_ridge(img: np.ndarray, sigma_pix: float):
    sm = gauss_smooth(img, sigma_pix)
    gy, gx = np.gradient(sm)
    hyy, hyx = np.gradient(gy)
    hxy, hxx = np.gradient(gx)
    hxy = 0.5 * (hxy + hyx)
    tr = hxx + hyy
    det = hxx * hyy - hxy ** 2
    disc = np.sqrt(np.maximum(tr ** 2 / 4 - det, 0))
    l1 = tr / 2 - disc          # most negative
    l2 = tr / 2 + disc
    ridge = -l1 - np.abs(l2)
    aniso = np.abs(l2) / np.maximum(np.abs(l1), 1e-30)
    # orientation of the ridge: eigenvector of l2 (along the line)
    # 0.5*atan2(2hxy, hxx-hyy) is the eigenvector of the larger eigenvalue (l2), which for a
    # bright ridge points along the line (verified on a synthetic line).
    along = (0.5 * np.degrees(np.arctan2(2 * hxy, hxx - hyy))) % 180.0
    return sm, ridge * sigma_pix ** 2, aniso, along  # scale-normalised ridge strength


def subtract_point_source(d: np.ndarray, x0: float, y0: float, fwhm_pix: float):
    """Fit and remove a beam-shaped point source at (x0, y0) (matched filter on a local plane),
    so the ridge measurement describes the surroundings, not the candidate itself."""
    ny, nx = d.shape
    sig = fwhm_pix / 2.3548
    yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - x0, yy - y0)
    ann = (r >= 1.5 * fwhm_pix) & (r <= 4 * fwhm_pix) & np.isfinite(d)
    A = np.column_stack([np.ones(ann.sum()), xx[ann] - x0, yy[ann] - y0])
    coef = np.linalg.lstsq(A, d[ann], rcond=None)[0]
    plane = coef[0] + coef[1] * (xx - x0) + coef[2] * (yy - y0)
    g = np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) / (2 * sig ** 2))
    core = r <= 1.5 * fwhm_pix
    amp = float(np.nansum(((d - plane) * g)[core]) / np.sum((g * g)[core]))
    return d - max(amp, 0.0) * g, amp


def ridge_significance(d: np.ndarray, sigma_pix: float):
    """Scale-normalised ridge strength in units of its own robust scatter over the image,
    set to 0 where the structure is not line-like (anisotropy >= 0.3)."""
    _, ridge, aniso, along = hessian_ridge(d, sigma_pix)
    v = ridge[np.isfinite(ridge)]
    mad = 1.4826 * np.median(np.abs(v - np.median(v)))
    sig = np.where(np.isfinite(ridge) & (aniso < 0.3), ridge / mad, 0.0)
    return sig, along


def filament_metrics(sigmap: np.ndarray, x0: float, y0: float, pix: float, thresh: float = 4.0):
    """center_sig: strongest line-like ridge within one beam (4") of the position;
    nearest_arcsec: distance to the nearest ridge pixel above `thresh`;
    coverage: fraction of the 4-30" annulus covered by such ridge pixels."""
    ny, nx = sigmap.shape
    r0 = 40 / pix
    xa, xb = int(max(0, x0 - r0)), int(min(nx, x0 + r0 + 1))
    ya, yb = int(max(0, y0 - r0)), int(min(ny, y0 + r0 + 1))
    sub = sigmap[ya:yb, xa:xb]
    yy, xx = np.mgrid[ya:yb, xa:xb]
    rr = np.hypot(xx - x0, yy - y0) * pix
    center = float(np.max(sub[rr <= 4.0])) if (rr <= 4.0).any() else 0.0
    strong = sub >= thresh
    nearest = float(rr[strong].min()) if strong.any() else float("inf")
    ann = (rr >= 4) & (rr <= 30)
    coverage = float(strong[ann].mean()) if ann.any() else float("nan")
    return center, nearest, coverage


def aligned_ridge(sigmap: np.ndarray, x0: float, y0: float, pix: float,
                  rings=((8, 12), (12, 18), (18, 25), (25, 35), (35, 50)), min_sig=2.5, tol=20.0):
    """Does a filament point at the position without reaching it? For each ring, take the
    position angle (east of north) of the strongest line-like ridge; if >= 3 rings with
    ridge >= min_sig agree within +-tol deg, report that direction and the innermost ring
    where it is still >= 4 sigma (the 'gap' to the source)."""
    ny, nx = sigmap.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x0, yy - y0) * pix
    pa = np.degrees(np.arctan2(-(xx - x0), (yy - y0))) % 360  # image x increases to the west
    found = []
    for a, b in rings:
        m = (rr >= a) & (rr < b)
        k = int(np.argmax(np.where(m, sigmap, -1)))
        found.append((a, b, float(sigmap.flat[k]), float(pa.flat[k])))
    best = None
    for _, _, _, ang in found:
        agree = [f for f in found if f[2] >= min_sig and abs((f[3] - ang + 180) % 360 - 180) <= tol]
        if len(agree) >= 3 and (best is None or len(agree) > len(best[1])):
            best = (ang, agree)
    if best is None:
        return None
    strong = [f for f in best[1] if f[2] >= 4.0]
    gap = min(f[0] for f in strong) if strong else min(f[0] for f in best[1])
    angs = np.radians([f[3] for f in best[1]])
    mean_pa = float(np.degrees(np.arctan2(np.sin(angs).mean(), np.cos(angs).mean())) % 360)
    return dict(pa=mean_pa, gap_arcsec=float(gap), rings=found)


def random_alignment_gaps(I, pix: float, n: int = 400, seed: int = 5) -> np.ndarray:
    """Gap values (inf = not aligned) for the ALIGNED test at random positions."""
    d = np.asarray(I.data, dtype=float)
    sig3, _ = ridge_significance(d, 3.0 / pix / 2.0)
    rng = np.random.default_rng(seed)
    ny, nx = d.shape
    m = int(55 / pix)
    out = []
    for _ in range(n):
        a = aligned_ridge(sig3, rng.uniform(m, nx - m), rng.uniform(m, ny - m), pix)
        out.append(a["gap_arcsec"] if a else np.inf)
    return np.array(out)


def calibrate(d: np.ndarray, pix: float, fwhm_pix: float, scales, n: int = 300, seed: int = 0):
    """The same metrics at random positions in the image, to turn raw numbers into
    percentiles for this field (no source subtraction there: random spots have none)."""
    rng = np.random.default_rng(seed)
    ny, nx = d.shape
    m = int(45 / pix)
    maps = {s: ridge_significance(d, s / pix / 2.0)[0] for s in scales}
    out = {s: [] for s in scales}
    for _ in range(n):
        x, y = rng.uniform(m, nx - m), rng.uniform(m, ny - m)
        for s in scales:
            out[s].append(filament_metrics(maps[s], x, y, pix))
    return {s: np.array(v) for s, v in out.items()}


def analyse(label: str, I, out_dir: str):
    ra, dec = LABELS[label]
    w = I.wcs
    pix = w.pixel_scale_deg * 3600
    d = np.asarray(I.data, dtype=float)
    x0, y0 = (float(v) for v in w.radec_to_pix(ra, dec))
    xi, yi = int(round(x0)), int(round(y0))
    lines = [f"\n=== {label}  (RA {ra:.5f}, Dec {dec:.5f}) ==="]

    fwhm_pix = math.sqrt(float(I.header.get("BMAJ", 4 / 3600)) * float(I.header.get("BMIN", 4 / 3600))) * 3600 / pix
    resid, amp = subtract_point_source(d, x0, y0, fwhm_pix)
    lines.append(f"  point source removed: {amp * 1e3:.3f} mJy/beam (beam-shaped fit at the position)")
    scales = (3.0, 6.0, 12.0)
    cal = CALIBRATION.setdefault(id(I), calibrate(d, pix, fwhm_pix, scales))
    results = {}
    votes = 0
    for s_arcsec in scales:
        sigmap, along = ridge_significance(resid, s_arcsec / pix / 2.0)
        c, near, cov = filament_metrics(sigmap, x0, y0, pix)
        rc = cal[s_arcsec]
        pc = float((rc[:, 0] < c).mean() * 100)
        pn = float((rc[:, 1] > near).mean() * 100)   # % of random spots with a FARTHER ridge
        pv = float((rc[:, 2] < cov).mean() * 100)
        on = c >= 4.0
        votes += on
        ang = float(along[int(round(y0)), int(round(x0))])
        results[s_arcsec] = dict(center_sig=c, nearest=near, coverage=cov, pct_center=pc,
                                 pct_nearest=pn, pct_coverage=pv, on_ridge=on, angle=ang)
        lines.append(f"  scale {s_arcsec:4.1f}\": ridge through position {c:4.1f} sigma "
                     f"({'YES' if on else 'no'}; higher than {pc:3.0f}% of random spots), "
                     + (f"nearest ridge {near:5.1f}\" (closer than {pn:3.0f}% of random spots), "
                        if math.isfinite(near) else "no ridge within 40\", ") +
                     
                     f"ridge coverage 4-30\" {cov * 100:4.1f}% ({pv:3.0f}th pct)")
    sig3, _ = ridge_significance(resid, 3.0 / pix / 2.0)
    al = aligned_ridge(sig3, x0, y0, pix)
    if al:
        lines.append("  ridge by ring (3\" scale): " + " | ".join(
            f"{a}-{b}\": {v:.1f}s @PA{p:.0f}" for a, b, v, p in al["rings"]))
    if votes >= 2:
        verdict = "ON a filament"
    elif min(r["nearest"] for r in results.values()) <= 8:
        verdict = "NEXT TO a filament (within 8\")"
    elif al:
        gaps = ALIGN_CAL.setdefault(id(I), random_alignment_gaps(I, pix))
        chance = float(np.mean(gaps <= al["gap_arcsec"]) * 100)
        verdict = (f"ALIGNED: a filament points at it from PA {al['pa']:.0f} deg but fades out "
                   f"~{al['gap_arcsec']:.0f}\" before reaching it (seen by chance at {chance:.0f}% "
                   f"of random spots in this image, so {'NOT significant' if chance > 5 else 'significant'})")
    else:
        verdict = "ISOLATED"
    lines.append(f"  verdict: {verdict}")
    results[6.0]["angle"] = results[6.0]["angle"] if math.isfinite(results[6.0]["angle"]) else 0.0

    # brightness profiles across and along the strongest-scale ridge direction (6")
    ang = math.radians(results[6.0]["angle"])
    ux, uy = math.cos(ang), math.sin(ang)          # along ridge
    vx, vy = -uy, ux                                # across ridge
    t = np.arange(-40, 41) / pix                    # +-40"
    def prof(dx, dy):
        xs, ys = x0 + t * dx, y0 + t * dy
        vals = []
        for x, y in zip(xs, ys):
            xx, yy = int(round(x)), int(round(y))
            vals.append(np.nanmean(d[yy - 1:yy + 2, xx - 1:xx + 2]))
        return np.array(vals)
    p_along, p_across = prof(ux, uy), prof(vx, vy)
    # how far does emission persist along vs across? width where profile > half of (peak - floor)
    def extent(p):
        floor = np.nanpercentile(p, 10)
        c = p[len(p) // 2] - floor
        if not c > 0:
            return float("nan")
        above = (p - floor) >= 0.5 * c
        i = len(p) // 2
        lo = i
        while lo > 0 and above[lo - 1]:
            lo -= 1
        hi = i
        while hi < len(p) - 1 and above[hi + 1]:
            hi += 1
        return (hi - lo + 1) * pix
    lines.append(f"  extent above half-brightness: along ridge {extent(p_along):.1f}\", "
                 f"across ridge {extent(p_across):.1f}\"  (beam 4\")")
    print("\n".join(lines))
    plot(label, d, x0, y0, pix, p_along, p_across, t * pix, results, out_dir)
    results["verdict"] = verdict
    return results


def plot(label, d, x0, y0, pix, p_along, p_across, t_arcsec, results, out_dir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 4, figsize=(16, 4.4), dpi=140)
    for ax, size in zip(axes[:3], (360, 120, 40)):
        h = int(size / 2 / pix)
        xi, yi = int(round(x0)), int(round(y0))
        st = d[max(0, yi - h):yi + h + 1, max(0, xi - h):xi + h + 1]
        lo, hi = np.nanpercentile(st, [1, 99.7])
        ax.imshow(st, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, interpolation="nearest",
                  extent=[-size / 2, size / 2, -size / 2, size / 2])
        ax.add_patch(plt.Circle((0, 0), max(4, size / 25), fill=False, color="#f47230", lw=1.4))
        ax.set_title(f"{label}: {size // 60 if size >= 60 else size}{chr(39) if size >= 60 else chr(34)} across",
                     fontsize=9)
        ax.set_xlabel("arcsec (x)", fontsize=8)
        ax.tick_params(labelsize=7)
    ax = axes[3]
    ax.plot(t_arcsec, p_along * 1e3, color="#257de0", lw=2, label="along ridge direction")
    ax.plot(t_arcsec, p_across * 1e3, color="#f47230", lw=2, label="across ridge direction")
    ax.axvline(0, color="#999999", lw=0.8, ls=":")
    ax.set_xlabel("offset from candidate (arcsec)", fontsize=8)
    ax.set_ylabel("MeerKAT brightness (mJy/beam)", fontsize=8)
    ax.set_title("Brightness profiles (6\" ridge direction)", fontsize=9)
    ax.legend(fontsize=7, frameon=False)
    ax.tick_params(labelsize=7)
    fig.tight_layout()
    path = os.path.join(out_dir, f"env_{label}.png")
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")


CALIBRATION: dict = {}
ALIGN_CAL: dict = {}


def main():
    labels = sys.argv[1:] or ["T2b"]
    I = open_image(os.path.join(ROOT, "results", "cutout_StokesI.fits"))
    out_dir = os.path.join(ROOT, "results")
    for lab in labels:
        analyse(lab, I, out_dir)


if __name__ == "__main__":
    main()
