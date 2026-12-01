"""Minimal FITS image reader/writer and celestial WCS, using only numpy.

Why not astropy? It works without extra installs; if astropy is available you
can swap it in, but nothing here depends on it.

Supports: primary-HDU images, BITPIX 8/16/32/-32/-64, BSCALE/BZERO,
zenithal SIN and TAN projections (also NCP treated as SIN), equatorial or
Galactic axes, CDELT+CROTA2, PC or CD matrices.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

BLOCK = 2880
_DTYPES = {8: ">u1", 16: ">i2", 32: ">i4", 64: ">i8", -32: ">f4", -64: ">f8"}


# ----------------------------------------------------------------------------- header
def _parse_value(raw: str):
    raw = raw.strip()
    if raw.startswith("'"):
        end = raw.find("'", 1)
        while end != -1 and raw[end + 1:end + 2] == "'":  # escaped quote
            end = raw.find("'", end + 2)
        return raw[1:end].replace("''", "'").rstrip()
    val = raw.split("/", 1)[0].strip()
    if val in ("T", "F"):
        return val == "T"
    try:
        return int(val)
    except ValueError:
        pass
    try:
        return float(val.replace("D", "E"))
    except ValueError:
        return val


def read_header(path: str) -> tuple[dict, int]:
    """Return (header dict, byte offset of the data)."""
    header: dict = {}
    nbytes = 0
    with open(path, "rb") as fh:
        while True:
            block = fh.read(BLOCK)
            if len(block) < BLOCK:
                raise ValueError(f"{path}: truncated FITS header")
            nbytes += BLOCK
            for i in range(0, BLOCK, 80):
                card = block[i:i + 80].decode("ascii", errors="replace")
                key = card[:8].strip()
                if key == "END":
                    return header, nbytes
                if card[8:10] == "= ":
                    header[key] = _parse_value(card[10:])


@dataclass
class FitsImage:
    header: dict
    data: np.ndarray  # 2-D view (ny, nx), lazily memory-mapped

    @property
    def wcs(self) -> "CelestialWCS":
        return CelestialWCS(self.header)


def open_image(path: str) -> FitsImage:
    """Memory-map the primary image; extra degenerate axes (freq, Stokes) are
    dropped by taking their first plane."""
    hdr, offset = read_header(path)
    naxis = hdr["NAXIS"]
    shape = tuple(hdr[f"NAXIS{i}"] for i in range(naxis, 0, -1))
    arr = np.memmap(path, dtype=_DTYPES[hdr["BITPIX"]], mode="r", offset=offset, shape=shape)
    while arr.ndim > 2:
        arr = arr[0]
    if hdr.get("BSCALE", 1) != 1 or hdr.get("BZERO", 0) != 0:
        arr = arr * hdr.get("BSCALE", 1.0) + hdr.get("BZERO", 0.0)
    return FitsImage(hdr, arr)


def write_image(path: str, data: np.ndarray, header: dict) -> None:
    """Write a 2-D float32 primary image (used for cutouts and tests)."""
    data = np.asarray(data, dtype=">f4")
    cards = [("SIMPLE", True), ("BITPIX", -32), ("NAXIS", 2),
             ("NAXIS1", data.shape[1]), ("NAXIS2", data.shape[0])]
    skip = {"SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3", "NAXIS4",
            "END", "BSCALE", "BZERO", "EXTEND"}
    cards += [(k, v) for k, v in header.items() if k not in skip and not k.startswith("NAXIS")]
    lines = []
    for k, v in cards:
        if isinstance(v, bool):
            s = "T" if v else "F"
            lines.append(f"{k:<8}= {s:>20}")
        elif isinstance(v, (int, np.integer)):
            lines.append(f"{k:<8}= {int(v):>20d}")
        elif isinstance(v, (float, np.floating)):
            lines.append(f"{k:<8}= {float(v):>20.12E}")
        else:
            s = "'" + str(v).replace("'", "''") + "'"
            lines.append(f"{k:<8}= {s:<20}")
    lines.append("END")
    text = "".join(line[:80].ljust(80) for line in lines)
    text += " " * (-len(text) % BLOCK)
    raw = data.tobytes()
    raw += b"\0" * (-len(raw) % BLOCK)
    with open(path, "wb") as fh:
        fh.write(text.encode("ascii"))
        fh.write(raw)


# ----------------------------------------------------------------------------- coordinates
# IAU J2000 equatorial -> Galactic rotation matrix
_EQ2GAL = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                    [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                    [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])


def _lonlat_to_vec(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat)
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def _vec_to_lonlat(v):
    lon = np.degrees(np.arctan2(v[1], v[0])) % 360.0
    lat = np.degrees(np.arcsin(np.clip(v[2], -1, 1)))
    return lon, lat


def eq_to_gal(ra, dec):
    return _vec_to_lonlat(np.tensordot(_EQ2GAL, _lonlat_to_vec(ra, dec), axes=1))


def gal_to_eq(l, b):
    return _vec_to_lonlat(np.tensordot(_EQ2GAL.T, _lonlat_to_vec(l, b), axes=1))


def angular_sep_deg(lon1, lat1, lon2, lat2):
    """Great-circle separation in degrees (haversine; any spherical frame)."""
    lon1, lat1, lon2, lat2 = map(np.radians, (lon1, lat1, lon2, lat2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1))))


def parse_sexagesimal(ra_str: str, dec_str: str) -> tuple[float, float]:
    """'17:45:40.04', '-29:00:28.1' -> degrees."""
    h, m, s = (float(x) for x in ra_str.split(":"))
    sign = -1 if dec_str.strip().startswith("-") else 1
    d, dm, ds = (abs(float(x)) for x in dec_str.split(":"))
    return 15 * (h + m / 60 + s / 3600), sign * (d + dm / 60 + ds / 3600)


# ----------------------------------------------------------------------------- WCS
class CelestialWCS:
    """Zenithal (SIN/TAN) celestial WCS for the first two image axes.
    Pixel coordinates here are 0-based (numpy convention): x = column, y = row."""

    def __init__(self, hdr: dict):
        self.ctype1 = str(hdr.get("CTYPE1", "RA---SIN")).upper()
        self.ctype2 = str(hdr.get("CTYPE2", "DEC--SIN")).upper()
        self.proj = self.ctype1[-3:]
        if self.proj == "NCP":
            self.proj = "SIN"
        if self.proj not in ("SIN", "TAN"):
            raise NotImplementedError(f"projection {self.proj} not supported")
        self.galactic = self.ctype1.startswith("GLON")
        self.crval = np.array([hdr["CRVAL1"], hdr["CRVAL2"]], dtype=float)
        self.crpix = np.array([hdr["CRPIX1"], hdr["CRPIX2"]], dtype=float)
        if "CD1_1" in hdr:
            cd = np.array([[hdr.get("CD1_1", 0.0), hdr.get("CD1_2", 0.0)],
                           [hdr.get("CD2_1", 0.0), hdr.get("CD2_2", 0.0)]])
        else:
            cdelt = np.array([hdr["CDELT1"], hdr["CDELT2"]], dtype=float)
            if "PC1_1" in hdr:
                pc = np.array([[hdr.get("PC1_1", 1.0), hdr.get("PC1_2", 0.0)],
                               [hdr.get("PC2_1", 0.0), hdr.get("PC2_2", 1.0)]])
            else:
                rot = math.radians(hdr.get("CROTA2", 0.0))
                pc = np.array([[math.cos(rot), -math.sin(rot) * cdelt[1] / cdelt[0]],
                               [math.sin(rot) * cdelt[0] / cdelt[1], math.cos(rot)]])
            cd = np.diag(cdelt) @ pc
        self.cd = cd
        self.cd_inv = np.linalg.inv(cd)
        self.lonpole = float(hdr.get("LONPOLE", 180.0))

    @property
    def pixel_scale_deg(self) -> float:
        return float(math.sqrt(abs(np.linalg.det(self.cd))))

    # native spherical <-> celestial (zenithal, theta0 = 90)
    def _native_to_cel(self, phi, theta):
        a0, d0 = np.radians(self.crval)
        phi, theta = np.radians(phi), np.radians(theta)
        dphi = phi - math.radians(self.lonpole)
        lon = a0 + np.arctan2(-np.cos(theta) * np.sin(dphi),
                              np.sin(theta) * np.cos(d0) - np.cos(theta) * np.sin(d0) * np.cos(dphi))
        lat = np.arcsin(np.sin(theta) * np.sin(d0) + np.cos(theta) * np.cos(d0) * np.cos(dphi))
        return np.degrees(lon) % 360.0, np.degrees(lat)

    def _cel_to_native(self, lon, lat):
        a0, d0 = np.radians(self.crval)
        lon, lat = np.radians(lon), np.radians(lat)
        da = lon - a0
        phi = math.radians(self.lonpole) + np.arctan2(
            -np.cos(lat) * np.sin(da), np.sin(lat) * np.cos(d0) - np.cos(lat) * np.sin(d0) * np.cos(da))
        theta = np.arcsin(np.sin(lat) * np.sin(d0) + np.cos(lat) * np.cos(d0) * np.cos(da))
        return np.degrees(phi), np.degrees(theta)

    def pix_to_world(self, x, y):
        """0-based pixel -> (lon, lat) in the image's own frame, degrees."""
        p = np.array([np.asarray(x, float) + 1 - self.crpix[0], np.asarray(y, float) + 1 - self.crpix[1]])
        xi, eta = np.tensordot(self.cd, p, axes=1)  # degrees in projection plane
        r = np.radians(np.hypot(xi, eta))
        phi = np.degrees(np.arctan2(xi, -eta))
        theta = np.degrees(np.arccos(np.clip(r, -1, 1))) if self.proj == "SIN" else np.degrees(np.arctan2(1.0, r))
        return self._native_to_cel(phi, theta)

    def world_to_pix(self, lon, lat):
        phi, theta = self._cel_to_native(np.asarray(lon, float), np.asarray(lat, float))
        th = np.radians(theta)
        r = np.degrees(np.cos(th)) if self.proj == "SIN" else np.degrees(np.cos(th) / np.sin(th))
        xi = r * np.sin(np.radians(phi))
        eta = -r * np.cos(np.radians(phi))
        p = np.tensordot(self.cd_inv, np.array([xi, eta]), axes=1)
        return p[0] + self.crpix[0] - 1, p[1] + self.crpix[1] - 1

    # convenience: always accept equatorial input
    def radec_to_pix(self, ra, dec):
        if self.galactic:
            ra, dec = eq_to_gal(ra, dec)
        return self.world_to_pix(ra, dec)

    def pix_to_radec(self, x, y):
        lon, lat = self.pix_to_world(x, y)
        if self.galactic:
            return gal_to_eq(lon, lat)
        return lon, lat


def cutout(img: FitsImage, ra: float, dec: float, half_size_deg: float) -> FitsImage:
    """Square sub-image around (ra, dec), returned in memory with an updated header."""
    w = img.wcs
    x0, y0 = w.radec_to_pix(ra, dec)
    half = int(math.ceil(half_size_deg / w.pixel_scale_deg))
    ny, nx = img.data.shape
    xa, xb = max(0, int(round(float(x0))) - half), min(nx, int(round(float(x0))) + half + 1)
    ya, yb = max(0, int(round(float(y0))) - half), min(ny, int(round(float(y0))) + half + 1)
    if xa >= xb or ya >= yb:
        raise ValueError("requested position is outside the image")
    sub = np.array(img.data[ya:yb, xa:xb], dtype=np.float32)
    hdr = dict(img.header)
    hdr["CRPIX1"] = w.crpix[0] - xa
    hdr["CRPIX2"] = w.crpix[1] - ya
    for k in list(hdr):
        if k.startswith(("NAXIS", "CTYPE3", "CTYPE4", "CRVAL3", "CRVAL4", "CRPIX3", "CRPIX4",
                         "CDELT3", "CDELT4", "CUNIT3", "CUNIT4")):
            hdr.pop(k)
    hdr["NAXIS"] = 2
    return FitsImage(hdr, sub)
