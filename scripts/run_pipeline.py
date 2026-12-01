"""End-to-end: cut out the inner Galactic Center, find compact sources, rank pulsar candidates.

Usage (from the project root):
    python scripts/run_pipeline.py
    python scripts/run_pipeline.py --data-dir pulsar_data --out results --half-width 6
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pulsar_search import config  # noqa: E402
from pulsar_search.fits_io import cutout, open_image, parse_sexagesimal, write_image  # noqa: E402
from pulsar_search.select import classify  # noqa: E402
from pulsar_search.sources import find_compact_sources  # noqa: E402

FILES = {
    "I": "MeerKAT_Galactic_Centre_1284MHz-StokesI.fits",
    "alpha": "MeerKAT_Galactic_Centre_alpha.fits",
    "alpha_err": "MeerKAT_Galactic_Centre_alpha-error.fits",
}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=os.path.join(ROOT, "pulsar_data"))
    ap.add_argument("--out", default=os.path.join(ROOT, "results"))
    ap.add_argument("--half-width", type=float, default=config.CUTOUT_HALF_WIDTH_ARCMIN,
                    help="cutout half-width in arcmin around Sgr A*")
    ap.add_argument("--snr", type=float, default=config.SNR_THRESHOLD)
    ap.add_argument("--no-plot", action="store_true")
    args = ap.parse_args(argv)

    paths = {k: os.path.join(args.data_dir, v) for k, v in FILES.items()}
    if not os.path.exists(paths["I"]):
        sys.exit(f"Missing {paths['I']}\nDownload it from "
                 "https://archive-gw-1.kat.ac.za/public/repository/10.48479/fyst-hj47/index.html")
    os.makedirs(args.out, exist_ok=True)
    ra0, dec0 = parse_sexagesimal(*config.SGR_A_STAR)
    half_deg = args.half_width / 60

    print("Reading Stokes I and cutting out the inner region ...")
    I = cutout(open_image(paths["I"]), ra0, dec0, half_deg)
    write_image(os.path.join(args.out, "cutout_StokesI.fits"), I.data, I.header)
    alpha = alpha_err = None
    for key in ("alpha", "alpha_err"):
        if os.path.exists(paths[key]):
            c = cutout(open_image(paths[key]), ra0, dec0, half_deg)
            write_image(os.path.join(args.out, f"cutout_{key}.fits"), c.data, c.header)
            if key == "alpha":
                alpha = c
            else:
                alpha_err = c
        else:
            print(f"  (no {FILES[key]} - spectral cuts will be skipped)")

    pix = I.wcs.pixel_scale_deg * 3600
    print(f"  cutout {I.data.shape[1]}x{I.data.shape[0]} px at {pix:.2f}\"/px, "
          f"beam {I.header.get('BMAJ', 0) * 3600:.1f}\"x{I.header.get('BMIN', 0) * 3600:.1f}\"")

    print("Finding compact sources ...")
    sources = find_compact_sources(I, snr_threshold=args.snr)
    print(f"  {len(sources)} sources above {args.snr} sigma (local)")

    rows = classify(sources, alpha, alpha_err)
    out_csv = os.path.join(args.out, "candidates.csv")
    with open(out_csv, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()) if rows else ["none"])
        wr.writeheader()
        wr.writerows(rows)

    tiers = {t: sum(r["tier"] == t for r in rows) for t in ("1", "2", "3")}
    print(f"Candidates: tier1={tiers['1']}  tier2={tiers['2']}  tier3={tiers['3']}  "
          f"rejected={len(rows) - sum(tiers.values())}")
    beam = [r for r in rows if r["in_bl_deep_beam"]]
    print(f"Sources inside the BL deep-pointing beam (<{config.BL_BEAM_RADIUS_ARCSEC:.0f}\" of Sgr A*): {len(beam)}")
    for r in beam:
        print(f"  {r['sep_sgrA_arcsec']:6.1f}\"  S={r['peak_jy_beam'] * 1e3:8.3f} mJy/b  "
              f"alpha={r['alpha']:+.2f}  R={r['compactness']:.2f}  tier={r['tier']}  {r['known_match']}")
    print(f"Wrote {out_csv}")

    if not args.no_plot:
        try:
            plot(I, rows, os.path.join(args.out, "candidates_map.png"), ra0, dec0)
            stamps(I, rows, os.path.join(args.out, "candidate_stamps.png"))
        except ImportError:
            print("matplotlib not installed - skipping plot")


def plot(I, rows, path, ra0, dec0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    d = np.array(I.data, dtype=float)
    finite = d[np.isfinite(d)]
    lo, hi = np.percentile(finite, [1, 99.7])
    scale = max(hi - lo, 1e-12)
    img = np.arcsinh((np.clip(d, lo, hi) - lo) / (0.02 * scale))

    x0, y0 = I.wcs.radec_to_pix(ra0, dec0)
    pix_arcsec = I.wcs.pixel_scale_deg * 3600
    fig, ax = plt.subplots(figsize=(8.5, 8), dpi=150)
    ax.imshow(img, origin="lower", cmap="gray_r", interpolation="nearest")
    style = {"1": ("#f47230", "Tier 1: compact, confidently steep"),
             "2": ("#257de0", "Tier 2: compact, steep"),
             "3": ("#00b894", "Tier 3: compact, no spectral index")}
    for t, (col, lab) in style.items():
        pts = [(r["x"], r["y"]) for r in rows if r["tier"] == t]
        if pts:
            xs, ys = zip(*pts)
            ax.scatter(xs, ys, s=110, facecolors="none", edgecolors=col, linewidths=1.8, label=f"{lab} ({len(pts)})")
    for rad, lab in ((42, "BL deep beam (1.4')"), (240, "BL bulge (8')")):
        ax.add_patch(plt.Circle((float(x0), float(y0)), rad / pix_arcsec, fill=False,
                                ls=(0, (4, 3)), lw=1.2, color="#666666"))
        ax.annotate(lab, (float(x0), float(y0) + rad / pix_arcsec), xytext=(0, 4),
                    textcoords="offset points", ha="center", fontsize=8, color="#666666")
    ax.plot(float(x0), float(y0), "+", color="#ec4647", ms=12, mew=1.5)
    n = d.shape[0]
    ticks = np.arange(-math.floor(n / 2 * pix_arcsec / 60), math.floor(n / 2 * pix_arcsec / 60) + 1, 2)
    ax.set_xticks(float(x0) - ticks * 60 / pix_arcsec)  # RA increases to the left
    ax.set_xticklabels([f"{t:+d}" for t in ticks])
    ax.set_yticks(float(y0) + ticks * 60 / pix_arcsec)
    ax.set_yticklabels([f"{t:+d}" for t in ticks])
    ax.set_xlabel("RA offset from Sgr A* (arcmin, east to the left)")
    ax.set_ylabel("Dec offset from Sgr A* (arcmin)")
    ax.set_title("MeerKAT 1.28 GHz: compact pulsar-candidate sources around Sgr A*", loc="left", fontsize=11)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"Wrote {path}")


def stamps(I, rows, path, half_arcsec=30):
    """1' x 1' postage stamps of every tier 1-3 candidate, for visual vetting."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    cands = [r for r in rows if r["tier"] in ("1", "2", "3")]
    if not cands:
        return
    pix = I.wcs.pixel_scale_deg * 3600
    h = int(half_arcsec / pix)
    ncol = min(4, len(cands))
    nrow = math.ceil(len(cands) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.6 * ncol, 2.9 * nrow), dpi=150, squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, r in zip(axes.flat, cands):
        x, y = int(round(r["x"])), int(round(r["y"]))
        st = np.array(I.data[max(0, y - h):y + h + 1, max(0, x - h):x + h + 1], dtype=float)
        lo, hi = np.nanpercentile(st, [2, 99.8])
        ax.imshow(st, origin="lower", cmap="gray_r", vmin=lo, vmax=hi, interpolation="nearest")
        ax.add_patch(plt.Circle((r["x"] - max(0, x - h), r["y"] - max(0, y - h)), 4 / pix * 1.5,
                                fill=False, color="#f47230", lw=1.2))
        ra, dec = r["ra"] / 15, r["dec"]
        hh, mm = int(ra), (ra - int(ra)) * 60
        sg, dd = ("-" if dec < 0 else "+"), abs(dec)
        title = (f"Tier {r['tier']}  {hh:02d}h{mm:05.2f}m {sg}{int(dd):02d}d{(dd - int(dd)) * 60:04.1f}'\n"
                 f"S={r['peak_jy_beam'] * 1e3:.2f} mJy  a={r['alpha']:+.2f}  R={r['compactness']:.2f}")
        ax.set_title(title, fontsize=7)
    fig.suptitle("Candidate postage stamps (1' x 1', orange circle = source)", fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
