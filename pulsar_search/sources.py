"""Compact-source finding in a radio continuum image (numpy only).

The Galactic Center is full of bright extended emission (Sgr A West, filaments,
supernova remnants), so global noise is useless. Each peak is judged against a
local annulus: background = median, noise = 1.4826 x MAD.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict

import numpy as np

from .fits_io import FitsImage

GAUSS_ENCLOSED_1FWHM = 1 - math.exp(-4 * math.log(2))  # 0.9375: point-source flux inside r = 1 FWHM


@dataclass
class Source:
    x: float
    y: float
    ra: float
    dec: float
    peak_jy_beam: float        # background-subtracted peak
    local_bg_jy_beam: float
    local_rms_jy_beam: float
    snr: float
    int_flux_jy: float         # aperture flux, r = 1 beam FWHM, aperture-corrected
    compactness: float         # int / peak; ~1 for an unresolved source
    size_ratio: float          # second-moment size / beam size; ~1 if unresolved

    def as_dict(self):
        return asdict(self)


def beam_info(header: dict, default_fwhm_arcsec: float = 4.0):
    bmaj = float(header.get("BMAJ", default_fwhm_arcsec / 3600))
    bmin = float(header.get("BMIN", bmaj))
    return bmaj, bmin


def _tile_stats(img: np.ndarray, tile: int):
    """Coarse median/MAD maps (for the first-pass threshold only)."""
    ny, nx = img.shape
    bg = np.zeros_like(img, dtype=np.float32)
    rms = np.zeros_like(img, dtype=np.float32)
    for y0 in range(0, ny, tile):
        for x0 in range(0, nx, tile):
            blk = img[y0:y0 + tile, x0:x0 + tile]
            v = blk[np.isfinite(blk)]
            if v.size < 10:
                bg[y0:y0 + tile, x0:x0 + tile] = np.nan
                rms[y0:y0 + tile, x0:x0 + tile] = np.nan
                continue
            med = np.median(v)
            mad = 1.4826 * np.median(np.abs(v - med))
            bg[y0:y0 + tile, x0:x0 + tile] = med
            rms[y0:y0 + tile, x0:x0 + tile] = mad if mad > 0 else np.nan
    return bg, rms


def _local_maxima(img: np.ndarray, radius: int) -> np.ndarray:
    """Boolean mask of pixels equal to the max within a (2r+1)^2 box."""
    filled = np.where(np.isfinite(img), img, -np.inf)
    pad = np.pad(filled, radius, mode="constant", constant_values=-np.inf)
    mx = np.full_like(filled, -np.inf)
    ny, nx = filled.shape
    for dy in range(-radius, radius + 1):
        for dx in range(-radius, radius + 1):
            mx = np.maximum(mx, pad[radius + dy:radius + dy + ny, radius + dx:radius + dx + nx])
    return (filled == mx) & np.isfinite(img)


def find_compact_sources(image: FitsImage, snr_threshold: float = 5.0,
                         tile_beams: float = 10.0) -> list[Source]:
    data = np.asarray(image.data, dtype=np.float32)
    w = image.wcs
    pix_arcsec = w.pixel_scale_deg * 3600
    bmaj, bmin = beam_info(image.header)
    fwhm_pix = math.sqrt(bmaj * bmin) * 3600 / pix_arcsec
    sigma_pix = fwhm_pix / 2.3548
    beam_area_pix = math.pi / (4 * math.log(2)) * (bmaj * 3600 / pix_arcsec) * (bmin * 3600 / pix_arcsec)

    # Every local maximum is tested against its own annulus. (A tile-based first pass
    # misses sources sitting on the GC's strong diffuse gradients, so it is only used
    # as a very loose pre-filter: peak must exceed the tile median.)
    tile = max(16, int(round(tile_beams * fwhm_pix)))
    bg_t, _ = _tile_stats(data, tile)
    with np.errstate(invalid="ignore"):
        above = data > bg_t
    peaks = _local_maxima(data, max(1, int(round(fwhm_pix / 2)))) & above
    ys, xs = np.nonzero(peaks)

    r_in, r_out, r_ap = 1.5 * fwhm_pix, 3.0 * fwhm_pix, 1.0 * fwhm_pix
    R = int(math.ceil(r_out)) + 1
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    rr = np.hypot(xx, yy)
    ann_mask, ap_mask = (rr >= r_in) & (rr <= r_out), rr <= r_ap
    ny, nx = data.shape
    out: list[Source] = []
    for y, x in zip(ys, xs):
        if y - R < 0 or x - R < 0 or y + R >= ny or x + R >= nx:
            continue  # too close to the edge for a clean annulus
        stamp = data[y - R:y + R + 1, x - R:x + R + 1]
        ok = ann_mask & np.isfinite(stamp)
        if ok.sum() < 20:
            continue
        # Fit a plane to the annulus so smooth diffuse gradients don't count as noise.
        A = np.column_stack([np.ones(ok.sum()), xx[ok], yy[ok]])
        coef = np.linalg.lstsq(A, stamp[ok], rcond=None)[0]
        plane = coef[0] + coef[1] * xx + coef[2] * yy
        resid = stamp[ok] - plane[ok]
        med = float(np.median(resid))
        plane = plane + med
        rms = float(1.4826 * np.median(np.abs(resid - med)))
        if not rms > 0:
            continue
        bg = float(plane[R, R])
        peak = float(data[y, x]) - bg
        snr = peak / rms
        if snr < snr_threshold:
            continue
        sub = stamp - plane
        ap = sub[ap_mask]
        int_flux = float(np.nansum(ap)) / beam_area_pix / GAUSS_ENCLOSED_1FWHM
        # sub-pixel centroid and second-moment size inside the aperture
        wts = np.where(ap_mask, np.clip(np.nan_to_num(sub), 0, None), 0.0)
        tot = wts.sum()
        cx = float((wts * xx).sum() / tot)
        cy = float((wts * yy).sum() / tot)
        var = float((wts * ((xx - cx) ** 2 + (yy - cy) ** 2)).sum() / tot) / 2
        # second moment of a Gaussian truncated at r = 1 FWHM is smaller than sigma^2; calibrate
        trunc = _truncated_var_factor(r_ap / sigma_pix)
        size_ratio = math.sqrt(max(var, 1e-12) / trunc) / sigma_pix
        ra, dec = w.pix_to_radec(x + cx, y + cy)
        out.append(Source(float(x + cx), float(y + cy), float(ra), float(dec), peak, bg, rms, snr,
                          int_flux, int_flux / peak if peak > 0 else np.nan, size_ratio))

    # merge duplicates closer than one beam, keeping the brighter
    out.sort(key=lambda s: -s.peak_jy_beam)
    kept: list[Source] = []
    for s in out:
        if all(math.hypot(s.x - k.x, s.y - k.y) > fwhm_pix for k in kept):
            kept.append(s)
    return kept


def _truncated_var_factor(r_over_sigma: float) -> float:
    """Per-axis variance (in sigma^2 units) of a circular Gaussian truncated at radius r."""
    a = r_over_sigma ** 2 / 2
    # E[r^2]/2 for truncated 2-D Gaussian: 1 - a*exp(-a)/(1-exp(-a))
    return 1 - a * math.exp(-a) / (1 - math.exp(-a))
