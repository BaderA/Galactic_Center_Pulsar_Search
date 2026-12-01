"""Check the filament test on synthetic images with known answers.  Run: python tests/test_filament.py

A fake 12' MeerKAT-like field (1.1" pixels, 4" beam, correlated noise, smooth diffuse emission)
with two filaments, plus three 1 mJy point sources:
  ISO   - isolated, ~60" from any filament                 -> expect ISOLATED
  ON    - sitting on the middle of a filament              -> expect ON a filament
  END   - just past the end of a filament (PWN-like head)  -> expect ON or NEXT TO
  GAP   - on the line of a filament that fades out ~15" short -> expect ALIGNED
"""
import math
import os
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import inspect_environment as E  # noqa: E402
from pulsar_search.fits_io import FitsImage, CelestialWCS  # noqa: E402


def make_field(seed=0):
    n, pix, ra0, dec0 = 657, 1.1, 266.4168, -29.0078
    hdr = {"CTYPE1": "RA---TAN", "CTYPE2": "DEC--TAN", "CRVAL1": ra0, "CRVAL2": dec0,
           "CRPIX1": n / 2 + 0.5, "CRPIX2": n / 2 + 0.5, "CDELT1": -pix / 3600, "CDELT2": pix / 3600,
           "BMAJ": 4 / 3600, "BMIN": 4 / 3600}
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:n, 0:n].astype(float)
    sig = 4 / 2.3548 / pix
    wn = rng.normal(0, 1, (n, n))
    k = np.exp(-2 * (math.pi * sig) ** 2 * (np.fft.fftfreq(n)[:, None] ** 2 + np.fft.rfftfreq(n)[None, :] ** 2))
    noise = np.fft.irfft2(np.fft.rfft2(wn) * k, s=(n, n))
    img = noise / noise.std() * 0.1e-3                                   # 0.1 mJy/beam
    img += 3e-3 * np.exp(-((xx - 250) ** 2 + (yy - 380) ** 2) / (2 * 120 ** 2))  # diffuse glow

    def segment(x1, y1, x2, y2, amp):
        dx, dy = x2 - x1, y2 - y1
        L = math.hypot(dx, dy)
        t = np.clip(((xx - x1) * dx + (yy - y1) * dy) / L ** 2, 0, 1)
        dist = np.hypot(xx - (x1 + t * dx), yy - (y1 + t * dy))
        return amp * np.exp(-dist ** 2 / (2 * sig ** 2))
    img += segment(150, 200, 330, 420, 1.2e-3)       # filament 1
    img += segment(420, 160, 520, 260, 1.0e-3)       # filament 2, ends at (520, 260)
    # filament 3: runs toward (150, 560) from the south-east and stops ~15" (14 px) short
    img += segment(240, 470, 160, 550, 0.9e-3)
    pts = {"ISO": (420, 420), "ON": (240, 310), "END": (525.5, 265.5), "GAP": (150.0, 560.0)}
    for x, y in pts.values():
        img += 1.0e-3 * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sig ** 2))
    I = FitsImage(hdr, img)
    w = CelestialWCS(hdr)
    labels = {k: tuple(float(v) for v in w.pix_to_radec(x, y)) for k, (x, y) in pts.items()}
    return I, labels


def main():
    I, labels = make_field()
    E.LABELS.update(labels)
    expect = {"ISO": ("ISOLATED",), "ON": ("ON a filament",),
              "END": ("ON a filament", "NEXT TO a filament (within 8\")"), "GAP": ("ALIGNED",)}
    ok = True
    with tempfile.TemporaryDirectory() as tmp:
        for lab in ("ISO", "ON", "END", "GAP"):
            r = E.analyse(lab, I, tmp)
            good = any(r["verdict"].startswith(v) for v in expect[lab])
            ok &= good
            print(f"  -> {lab}: {r['verdict']}  [{'PASS' if good else 'FAIL'}]")
    print("ALL PASS" if ok else "SOME FAILED")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
