"""Self-tests that need no real data.  Run:  python tests/test_pipeline.py

1. WCS round trips (SIN/TAN, equatorial/Galactic) and Sgr A* Galactic coordinates.
2. FITS write -> read round trip.
3. End-to-end on a synthetic Galactic Center image with known injected sources.
"""
from __future__ import annotations

import math
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pulsar_search import config  # noqa: E402
from pulsar_search.fits_io import (CelestialWCS, angular_sep_deg, eq_to_gal, gal_to_eq,  # noqa: E402
                                   open_image, parse_sexagesimal, write_image)
from pulsar_search.select import classify  # noqa: E402
from pulsar_search.sources import find_compact_sources  # noqa: E402

RA0, DEC0 = parse_sexagesimal(*config.SGR_A_STAR)


def hdr(proj="SIN", galactic=False, n=600, pix_arcsec=1.5, crval=None):
    c1, c2 = ("GLON-", "GLAT-") if galactic else ("RA---", "DEC--")
    if crval is None:
        crval = eq_to_gal(RA0 + 0.05, DEC0 - 0.04) if galactic else (RA0 + 0.05, DEC0 - 0.04)
    return {"CTYPE1": c1 + proj, "CTYPE2": c2 + proj, "CRVAL1": float(crval[0]), "CRVAL2": float(crval[1]),
            "CRPIX1": n / 2 + 0.5, "CRPIX2": n / 2 + 0.5, "CDELT1": -pix_arcsec / 3600,
            "CDELT2": pix_arcsec / 3600, "BMAJ": 4 / 3600, "BMIN": 4 / 3600, "BUNIT": "JY/BEAM"}


def test_wcs():
    l, b = eq_to_gal(RA0, DEC0)
    assert abs(((l + 180) % 360) - 180 - (-0.0558)) < 2e-3 and abs(b - (-0.0462)) < 2e-3, (l, b)
    ra, dec = gal_to_eq(l, b)
    assert angular_sep_deg(ra, dec, RA0, DEC0) * 3600 < 1e-6
    for proj in ("SIN", "TAN"):
        for gal in (False, True):
            w = CelestialWCS(hdr(proj, gal))
            xs, ys = np.array([0.0, 123.4, 599.0]), np.array([0.0, 456.7, 599.0])
            ra, dec = w.pix_to_radec(xs, ys)
            x2, y2 = w.radec_to_pix(ra, dec)
            assert np.allclose(xs, x2, atol=1e-6) and np.allclose(ys, y2, atol=1e-6), (proj, gal)
            # one pixel step = one pixel scale on the sky
            r1, d1 = w.pix_to_radec(300.0, 300.0)
            r2, d2 = w.pix_to_radec(301.0, 300.0)
            assert abs(angular_sep_deg(r1, d1, r2, d2) * 3600 - 1.5) < 1e-3
    print("WCS: ok")


def synthetic_dataset(tmp):
    rng = np.random.default_rng(1)
    n, pix = 600, 1.5
    h = hdr(n=n, pix_arcsec=pix, crval=(RA0, DEC0))
    w = CelestialWCS(h)
    yy, xx = np.mgrid[0:n, 0:n].astype(float)
    sig = 4 / 2.3548 / pix
    img = rng.normal(0, 20e-6, (n, n))                                   # 20 uJy/beam noise
    img += 2e-3 * np.exp(-((xx - 250) ** 2 + (yy - 320) ** 2) / (2 * 80 ** 2))  # broad diffuse emission
    # filament (extended): a long ridge
    img += 0.6e-3 * np.exp(-((xx - 0.4 * yy - 300) ** 2) / (2 * 3 ** 2)) * (np.abs(yy - 150) < 60)
    truth = []  # (dx_arcsec, dy_arcsec, peak_Jy, alpha, size_factor)
    inj = [(-20, 15, 0.40e-3, -2.0, 1.0),   # inside BL beam, steep, compact -> tier 1
           (60, -90, 0.30e-3, -1.4, 1.0),   # steep compact -> tier 1 or 2
           (-150, 100, 0.25e-3, -0.1, 1.0), # flat compact (AGN-like) -> rejected
           (120, 160, 0.30e-3, -1.8, 3.0),  # steep but resolved -> rejected: extended
           (-200, -200, 0.20e-3, np.nan, 1.0)]  # masked alpha -> tier 3
    x0, y0 = w.radec_to_pix(RA0, DEC0)
    for dx, dy, pk, a, f in inj:
        x, y = float(x0) - dx / pix, float(y0) + dy / pix
        s = sig * f
        img += pk * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s ** 2))
        truth.append((x, y, a, f))
    write_image(os.path.join(tmp, "I.fits"), img, h)
    # alpha map on a coarser grid (like the real 8" product)
    ha = hdr(n=300, pix_arcsec=3.0, crval=(RA0, DEC0))
    wa = CelestialWCS(ha)
    amap = np.full((300, 300), -0.6) + rng.normal(0, 0.05, (300, 300))
    emap = np.full((300, 300), 0.15)
    for x, y, a, _ in truth:
        ra, dec = w.pix_to_radec(x, y)
        xa, ya = wa.radec_to_pix(ra, dec)
        xa, ya = int(round(float(xa))), int(round(float(ya)))
        amap[ya - 2:ya + 3, xa - 2:xa + 3] = a
    write_image(os.path.join(tmp, "alpha.fits"), amap, ha)
    write_image(os.path.join(tmp, "alpha_err.fits"), emap, ha)
    return truth


def test_end_to_end():
    with tempfile.TemporaryDirectory() as tmp:
        truth = synthetic_dataset(tmp)
        I = open_image(os.path.join(tmp, "I.fits"))
        assert I.data.shape == (600, 600)
        srcs = find_compact_sources(I, snr_threshold=5)
        rows = classify(srcs, open_image(os.path.join(tmp, "alpha.fits")),
                        open_image(os.path.join(tmp, "alpha_err.fits")))

        def nearest(x, y):
            return min(rows, key=lambda r: math.hypot(r["x"] - x, r["y"] - y))

        expected = ["1", "1|2", "rejected: flat spectrum", "rejected: extended", "3"]
        for (x, y, a, f), exp in zip(truth, expected):
            r = nearest(x, y)
            d = math.hypot(r["x"] - x, r["y"] - y)
            assert d < 1.5, f"source at {x:.0f},{y:.0f} not found (nearest {d:.1f} px)"
            assert r["tier"] in exp.split("|"), f"expected {exp}, got {r['tier']} (alpha={r['alpha']}, R={r['compactness']:.2f})"
            print(f"  injected alpha={a:+.1f} size x{f:.0f} -> tier {r['tier']:<24} "
                  f"S/N={r['snr']:.0f} R={r['compactness']:.2f} size={r['size_ratio']:.2f}")
        inbeam = [r for r in rows if r["in_bl_deep_beam"] and r["tier"] in ("1", "2", "3")]
        assert len(inbeam) == 1, inbeam
        spurious = [r for r in rows if r["tier"] in ("1", "2", "3")
                    and min(math.hypot(r["x"] - x, r["y"] - y) for x, y, _, _ in truth) > 3]
        print(f"  spurious candidates from noise/diffuse emission/filament: {len(spurious)}")
        assert len(spurious) <= 2, spurious
    print("End-to-end: ok")


if __name__ == "__main__":
    test_wcs()
    with tempfile.TemporaryDirectory() as t:
        d = np.arange(12, dtype=np.float32).reshape(3, 4)
        write_image(os.path.join(t, "x.fits"), d, {"CTYPE1": "RA---SIN", "OBJECT": "it's a test"})
        im = open_image(os.path.join(t, "x.fits"))
        assert np.array_equal(np.asarray(im.data), d) and im.header["OBJECT"] == "it's a test"
    print("FITS round trip: ok")
    test_end_to_end()
    print("ALL TESTS PASSED")
