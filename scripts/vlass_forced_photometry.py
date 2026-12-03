"""Measure each candidate in every VLASS (3 GHz) epoch: detection, flux, or upper limit.

Data source: Canadian Astronomy Data Centre (CADC) VLASS collection, Quick Look images.
For each candidate the script:
  1. asks CADC which VLASS images cover the position (ObsCore TAP query),
  2. downloads a small cutout (SODA service) of the image and its rms map, saving them
     in pulsar_data/vlass/ (falls back to the full ~55 MB tile if a cutout fails),
  3. measures the peak within 1.5" of the MeerKAT position, the local noise, and reports
     S/N, a 3-sigma upper limit, and the 1.28 -> 3 GHz spectral index.

Run from the project root (needs internet; numpy only):
    python scripts/vlass_forced_photometry.py               # tiers 1-3 from results/candidates.csv
    python scripts/vlass_forced_photometry.py --only T2b    # one candidate (labels as in RESULTS.md)
    python scripts/vlass_forced_photometry.py --product se  # Single Epoch images, where they exist
Outputs: results/vlass_photometry.csv and results/vlass_stamps.png

Caveats: Quick Look fluxes run ~10% low (Gordon et al. 2021) and positions are good to ~1".
Different epochs have slightly different beams, so compare S/N and upper limits, not small
flux differences.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.fits_io import angular_sep_deg, open_image  # noqa: E402

TAP = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
DATALINK = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/datalink"
SODA = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
NS = {"v": "http://www.ivoa.net/xml/VOTable/v1.3"}

# Candidate labels used in RESULTS.md (matched to candidates.csv by position)
LABELS = {
    "T1": (266.49017, -29.07383), "T2a": (266.39871, -29.04647), "T2b": (266.39246, -29.06022),
    "T2c": (266.34592, -29.03358), "T3a": (266.40187, -29.09536), "T3b": (266.33771, -28.91228),
    "T3c": (266.51300, -29.09408),
}


def http_get(url: str, tries: int = 3, timeout: int = 120) -> bytes:
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Galactic_Center_Pulsar_Search/1.0"})
            return urllib.request.urlopen(req, timeout=timeout).read()
        except Exception as e:  # noqa: BLE001
            if i == tries - 1:
                raise
            print(f"    retry after error: {e}")
            time.sleep(3 * (i + 1))


PRODUCTS = {"quicklook": "quicklook", "se": "continuum_imaging"}


def vlass_images(ra: float, dec: float, product: str = "quicklook") -> list[dict]:
    """VLASS images covering (ra, dec). product: 'quicklook' (all epochs, fast processing)
    or 'se' (Single Epoch 'continuum_imaging': better cleaned, but not produced everywhere;
    as of 2026-11-30 CADC has none for the Galactic Center tile T03t27)."""
    suffix = PRODUCTS[product]
    q = ("SELECT obs_id, obs_publisher_did, t_min FROM ivoa.ObsCore "
         "WHERE obs_collection='VLASS' AND dataproduct_type='image' "
         f"AND obs_publisher_did LIKE '%.{suffix}' "
         f"AND INTERSECTS(POINT('ICRS',{ra:.6f},{dec:.6f}), s_region)=1 ORDER BY obs_id")
    url = TAP + "?" + urllib.parse.urlencode({"LANG": "ADQL", "FORMAT": "tsv", "QUERY": q})
    lines = http_get(url).decode().strip().splitlines()
    cols = lines[0].split("\t")
    return [dict(zip(cols, ln.split("\t"))) for ln in lines[1:]]


def datalink_files(did: str) -> dict:
    """Return {'image': file_id, 'rms': file_id, 'image_url': ..., 'rms_url': ...}."""
    xml = http_get(DATALINK + "?" + urllib.parse.urlencode({"ID": did}))
    root = ET.fromstring(xml)
    fields = [f.get("name") for f in root.iter("{%s}FIELD" % NS["v"])]
    out = {}
    fits_rows = []
    for tr in root.iter("{%s}TR" % NS["v"]):
        row = dict(zip(fields, [(td.text or "") for td in tr.findall("v:TD", NS)]))
        url = row.get("access_url", "")
        if url.endswith(".fits"):
            fits_rows.append((url, row.get("semantics", "")))
    # Stokes I total-intensity (tt0) image and its rms map. Single Epoch planes also carry
    # tt1 / alpha / psf / residual files, which are skipped.
    skip = ("alpha", "tt1", "psf", "residual", "model", "pb.", ".mask")
    for url, sem in fits_rows:
        name = url.rsplit("/", 1)[-1]
        fid = url.split("/files/", 1)[-1]
        if any(k in name for k in skip):
            continue
        if ".rms." in name:
            if "tt0" in name or "rms" not in out:
                out["rms"], out["rms_url"] = fid, url
        elif "tt0" in name or sem == "#this":
            if "image" not in out or "pbcor.tt0" in name:
                out["image"], out["image_url"] = fid, url
    return out


def fetch_fits(file_id: str, full_url: str, ra: float, dec: float, path: str, radius_deg: float):
    if os.path.exists(path) and os.path.getsize(path) > 2880:
        return path
    url = SODA + "?" + urllib.parse.urlencode({"ID": file_id, "CIRCLE": f"{ra:.6f} {dec:.6f} {radius_deg}"})
    try:
        data = http_get(url)
        if not data.startswith(b"SIMPLE"):
            raise ValueError("cutout did not return FITS")
    except Exception as e:  # noqa: BLE001
        print(f"    cutout failed ({e}); downloading the full tile (~55 MB) instead")
        data = http_get(full_url, timeout=600)
    with open(path, "wb") as fh:
        fh.write(data)
    return path


def measure(img_path: str, rms_path: str | None, ra: float, dec: float):
    """Forced photometry with a beam-shaped matched filter at the MeerKAT position.

    Flux = sum(d * g) / sum(g * g) with g the restoring beam centred on the position, after
    removing a plane fitted to the 6-20" annulus (handles diffuse GC emission). This is an
    unbiased point-source peak estimate. The noise is measured empirically by applying the
    same filter at ~60 positions in the 8-20" annulus (accounts for correlated noise and
    sidelobes); the pipeline rms map is reported alongside for reference."""
    im = open_image(img_path)
    d = np.asarray(im.data, dtype=float)
    w = im.wcs
    x0, y0 = (float(v) for v in w.radec_to_pix(ra, dec))
    pix = w.pixel_scale_deg * 3600
    ny, nx = d.shape
    if not (0 <= x0 < nx and 0 <= y0 < ny):
        return None
    bmaj = float(im.header.get("BMAJ", 2.5 / 3600)) * 3600
    bmin = float(im.header.get("BMIN", bmaj / 3600)) * 3600
    sig = math.sqrt(bmaj * bmin) / 2.3548 / pix  # pixels (circularised beam)
    yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - x0, yy - y0) * pix
    ann = (r >= 6) & (r <= 20) & np.isfinite(d)
    if ann.sum() < 30:
        return None
    A = np.column_stack([np.ones(ann.sum()), xx[ann] - x0, yy[ann] - y0])
    coef = np.linalg.lstsq(A, d[ann], rcond=None)[0]
    plane = coef[0] + coef[1] * (xx - x0) + coef[2] * (yy - y0)
    resid_ann = d[ann] - plane[ann]
    sub = d - plane - np.median(resid_ann)
    rad = int(math.ceil(3 * sig))

    def filt(xc, yc):
        xi, yi = int(round(xc)), int(round(yc))
        if xi - rad < 0 or yi - rad < 0 or xi + rad >= nx or yi + rad >= ny:
            return float("nan")
        st = sub[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1]
        gy, gx = np.mgrid[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1]
        g = np.exp(-((gx - xc) ** 2 + (gy - yc) ** 2) / (2 * sig ** 2))
        ok = np.isfinite(st)
        return float((st[ok] * g[ok]).sum() / (g[ok] ** 2).sum())

    flux = filt(x0, y0)
    rng = np.random.default_rng(0)
    samples = []
    for _ in range(200):
        rr = rng.uniform(8, 20) / pix
        th = rng.uniform(0, 2 * math.pi)
        v = filt(x0 + rr * math.cos(th), y0 + rr * math.sin(th))
        if np.isfinite(v):
            samples.append(v)
        if len(samples) >= 60:
            break
    samples = np.array(samples)
    rms = float(1.4826 * np.median(np.abs(samples - np.median(samples)))) if samples.size >= 10 else float("nan")
    map_rms = float("nan")
    if rms_path and os.path.exists(rms_path):
        rm = open_image(rms_path)
        xr, yr = (int(round(float(v))) for v in rm.wcs.radec_to_pix(ra, dec))
        if 0 <= yr < rm.data.shape[0] and 0 <= xr < rm.data.shape[1]:
            map_rms = float(rm.data[yr, xr])
    if not rms > 0:
        rms = map_rms
    date = im.header.get("DATE-OBS", "")
    return dict(peak_mJy=flux * 1e3, rms_mJy=rms * 1e3, map_rms_mJy=map_rms * 1e3,
                snr=flux / rms if rms > 0 else float("nan"),
                bmaj_arcsec=bmaj, date=str(date)[:10], stamp=d, x0=x0, y0=y0, pix=pix)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--candidates", default=os.path.join(ROOT, "results", "candidates.csv"))
    ap.add_argument("--only", nargs="*", help="labels, e.g. T2b T2c")
    ap.add_argument("--radius-arcmin", type=float, default=1.0, help="cutout radius")
    ap.add_argument("--product", choices=sorted(PRODUCTS), default="quicklook",
                    help="quicklook (default) or se (Single Epoch, where available)")
    args = ap.parse_args()

    cands = [r for r in csv.DictReader(open(args.candidates)) if r["tier"] in ("1", "2", "3")]
    for c in cands:  # attach labels by position
        c["label"] = min(LABELS, key=lambda k: angular_sep_deg(float(c["ra"]), float(c["dec"]), *LABELS[k]))
    if args.only:
        cands = [c for c in cands if c["label"] in args.only]

    outdir = os.path.join(ROOT, "pulsar_data", "vlass")
    os.makedirs(outdir, exist_ok=True)
    rows, stamps = [], []
    for c in cands:
        ra, dec = float(c["ra"]), float(c["dec"])
        s128 = float(c["peak_jy_beam"]) * 1e3
        print(f"\n{c['label']}  RA={ra:.5f} Dec={dec:.5f}  MeerKAT 1.28 GHz: {s128:.3f} mJy/beam")
        try:
            obs = vlass_images(ra, dec, args.product)
        except Exception as e:  # noqa: BLE001
            print(f"  CADC query failed: {e}")
            continue
        if not obs:
            print(f"  no VLASS {args.product} images cover this position")
        for o in obs:
            epoch = o["obs_id"].split(".T")[0]
            try:
                files = datalink_files(o["obs_publisher_did"])
                if "image" not in files:
                    print(f"  {epoch}: no image file listed (not processed yet?)")
                    continue
                tag = f"{c['label']}_{epoch}" + ("" if args.product == "quicklook" else f"_{args.product}")
                ip = fetch_fits(files["image"], files["image_url"], ra, dec,
                                os.path.join(outdir, f"{tag}_image.fits"), args.radius_arcmin / 60)
                rp = None
                if "rms" in files:
                    rp = fetch_fits(files["rms"], files["rms_url"], ra, dec,
                                    os.path.join(outdir, f"{tag}_rms.fits"), args.radius_arcmin / 60)
                m = measure(ip, rp, ra, dec)
            except Exception as e:  # noqa: BLE001
                print(f"  {epoch}: failed ({e})")
                continue
            if m is None:
                print(f"  {epoch}: position not usable in image")
                continue
            det = m["snr"] >= 4
            s3 = m["peak_mJy"] if det else 3 * m["rms_mJy"]
            alpha = math.log(s3 / s128) / math.log(3.0 / 1.284) if s3 > 0 and s128 > 0 else float("nan")
            verdict = "DETECTED" if det else ("marginal" if m["snr"] >= 3 else "not detected")
            print(f"  {epoch} ({m['date']}): peak {m['peak_mJy']:.3f} +/- {m['rms_mJy']:.3f} mJy/beam "
                  f"(S/N {m['snr']:.1f}) -> {verdict}; alpha(1.28-3 GHz) "
                  f"{'=' if det else '<='} {alpha:+.2f}")
            rows.append(dict(label=c["label"], tier=c["tier"], product=args.product, epoch=epoch, date=m["date"],
                             peak_mJy=round(m["peak_mJy"], 4), rms_mJy=round(m["rms_mJy"], 4),
                             snr=round(m["snr"], 2), detected=det, meerkat_mJy=round(s128, 4),
                             alpha_128_3GHz=round(alpha, 2), alpha_is_limit=not det,
                             map_rms_mJy=round(m["map_rms_mJy"], 4),
                             bmaj_arcsec=round(m["bmaj_arcsec"], 2)))
            stamps.append((f"{c['label']} {epoch}{'' if args.product == 'quicklook' else ' SE'}\nS/N {m['snr']:.1f}", m))

    if not rows:
        print("\nNo measurements made.")
        return
    sfx = "" if args.product == "quicklook" else f"_{args.product}"
    out_csv = os.path.join(ROOT, "results", f"vlass_photometry{sfx}.csv")
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_csv}")
    try:
        plot_stamps(stamps, os.path.join(ROOT, "results", f"vlass_stamps{sfx}.png"))
    except ImportError:
        pass


def plot_stamps(stamps, path, half_arcsec=20):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(stamps)
    ncol = min(4, n)
    nrow = math.ceil(n / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.4 * ncol, 2.6 * nrow), dpi=150, squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, (title, m) in zip(axes.flat, stamps):
        h = int(half_arcsec / m["pix"])
        x, y = int(round(m["x0"])), int(round(m["y0"]))
        st = m["stamp"][max(0, y - h):y + h + 1, max(0, x - h):x + h + 1]
        lo, hi = np.nanpercentile(st, [2, 99.5])
        ax.imshow(st, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, interpolation="nearest")
        ax.add_patch(plt.Circle((m["x0"] - max(0, x - h), m["y0"] - max(0, y - h)), 3 / m["pix"],
                                fill=False, color="#f47230", lw=1.2))
        ax.set_title(title, fontsize=7)
    fig.suptitle("VLASS 3 GHz cutouts at candidate positions (40\" x 40\", circle r = 3\")", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(path)
    plt.close(fig)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
