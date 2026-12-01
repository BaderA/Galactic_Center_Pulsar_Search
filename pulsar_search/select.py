"""Turn compact sources into ranked pulsar candidates.

Selection logic (thresholds live in config.py):
  * compact      : compactness < MAX_COMPACTNESS   (Frail et al. 2024 used R < 1.5)
  * steep        : spectral index alpha <= STEEP_ALPHA  (pulsars average about -1.6)
  * tier 1       : compact AND confidently steep (alpha + 2*err <= STEEP_ALPHA)
  * tier 2       : compact AND steep, but less certain
  * tier 3       : compact, no usable spectral index (masked in the alpha map)
  * rejected     : everything else
Without Stokes V we cannot use circular polarization here, so every candidate
should be treated as "worth a look", not "likely pulsar".
"""
from __future__ import annotations

import math

import numpy as np

from . import config
from .fits_io import FitsImage, angular_sep_deg, parse_sexagesimal
from .sources import Source


def sample_map(img: FitsImage, ra: float, dec: float, box: int = 1) -> float:
    """Nan-median of the (2*box+1)^2 pixels around (ra, dec) in another image's grid."""
    x, y = img.wcs.radec_to_pix(ra, dec)
    xi, yi = int(round(float(x))), int(round(float(y)))
    ny, nx = img.data.shape
    if not (0 <= xi < nx and 0 <= yi < ny):
        return float("nan")
    v = np.asarray(img.data[max(0, yi - box):yi + box + 1, max(0, xi - box):xi + box + 1], dtype=float)
    v = v[np.isfinite(v)]
    return float(np.median(v)) if v.size else float("nan")


def classify(sources: list[Source], alpha: FitsImage | None, alpha_err: FitsImage | None) -> list[dict]:
    ref_ra, ref_dec = parse_sexagesimal(*config.SGR_A_STAR)
    known = {name: parse_sexagesimal(r, d) for name, (r, d) in config.KNOWN_SOURCES.items()}
    rows = []
    for s in sources:
        a = sample_map(alpha, s.ra, s.dec) if alpha is not None else float("nan")
        ae = sample_map(alpha_err, s.ra, s.dec) if alpha_err is not None else float("nan")
        sep_arcsec = float(angular_sep_deg(s.ra, s.dec, ref_ra, ref_dec)) * 3600
        match = [n for n, (r, d) in known.items()
                 if float(angular_sep_deg(s.ra, s.dec, r, d)) * 3600 <= config.MATCH_RADIUS_ARCSEC]
        compact = s.compactness < config.MAX_COMPACTNESS
        if not compact:
            tier = "rejected: extended"
        elif math.isnan(a):
            tier = "3"
        elif not math.isnan(ae) and a + 2 * ae <= config.STEEP_ALPHA:
            tier = "1"
        elif a <= config.STEEP_ALPHA:
            tier = "2"
        else:
            tier = "rejected: flat spectrum"
        row = s.as_dict()
        row.update(alpha=a, alpha_err=ae, sep_sgrA_arcsec=sep_arcsec,
                   in_bl_deep_beam=sep_arcsec <= config.BL_BEAM_RADIUS_ARCSEC,
                   in_bl_bulge=sep_arcsec <= config.BL_BULGE_RADIUS_ARCSEC,
                   known_match=";".join(match), tier=tier)
        rows.append(row)
    order = {"1": 0, "2": 1, "3": 2}
    rows.sort(key=lambda r: (order.get(r["tier"], 9), r["sep_sgrA_arcsec"]))
    return rows
