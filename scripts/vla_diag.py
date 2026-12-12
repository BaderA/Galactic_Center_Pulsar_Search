"""Diagnostic pictures of a vla_stokes_v.py image: full-field residual (I, V) and the restored image
around T2b/T2c, to see where the stripes near the targets come from.

Usage (casa-venv):  python scripts/vla_diag.py ~/vla_work/19A-397_0825_v3 --tag 19A-397_0825_v3
Writes results/vla/<tag>_diag.png and <tag>_diag.json (rms in rings around Sgr A*).
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vla_stokes_v import TARGETS, ROOT  # noqa: E402


def load(path):
    import casatools
    ia = casatools.image()
    ia.open(path)
    d = ia.getchunk()
    cs = ia.coordsys()
    ia.close()
    return d, cs


def topix(cs, ra, dec):
    import casatools
    qa = casatools.quanta()
    wv = list(cs.referencevalue()["numeric"])
    wv[0] = qa.convert(qa.quantity(ra), "rad")["value"]
    wv[1] = qa.convert(qa.quantity(dec), "rad")["value"]
    p = cs.topixel(wv)["numeric"]
    return p[0], p[1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("img", help="image basename, e.g. ~/vla_work/19A-397_0825_v3")
    ap.add_argument("--tag", required=True)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "vla"))
    a = ap.parse_args()
    base = os.path.expanduser(a.img)
    suf = ".tt0" if os.path.exists(base + ".image.tt0") else ""
    res, cs = load(base + ".residual" + suf)
    img, _ = load(base + ".image" + suf)
    incr = abs(cs.increment()["numeric"][0]) * 206264.806
    rI, rV = res[:, :, 0, 0], res[:, :, 1, 0]
    iI, iV = img[:, :, 0, 0], img[:, :, 1, 0]
    pos = {k: topix(cs, *v) for k, v in TARGETS.items()}
    # rms in rings around Sgr A*
    nx, ny = rI.shape
    xx, yy = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    sx, sy = pos["SgrA*"]
    r = np.hypot(xx - sx, yy - sy) * incr / 60
    rings = {}
    for lo in np.arange(0, 3.5, 0.5):
        m = (r >= lo) & (r < lo + 0.5)
        if m.sum() > 100:
            f = lambda a_: float(1.4826 * np.median(np.abs(a_[m] - np.median(a_[m]))) * 1e6)
            rings[f"{lo:.1f}-{lo + 0.5:.1f}'"] = {"resid_I_rms_uJy": round(f(rI), 1), "resid_V_rms_uJy": round(f(rV), 1)}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ds = 4
    fig, ax = plt.subplots(2, 2, figsize=(12, 11))
    panels = [(ax[0, 0], rI, "residual I (full field)", 1000), (ax[0, 1], rV, "residual V (full field)", 100),
              (ax[1, 0], iI, "restored I, 60\" around T2b", None), (ax[1, 1], iV, "restored V, 60\" around T2b", None)]
    for k, (a_, d, title, lim) in enumerate(panels):
        if k < 2:
            dd = d[::ds, ::ds].T * 1e6
            a_.imshow(dd, origin="lower", cmap="RdBu_r", vmin=-lim, vmax=lim)
            for name, (px, py) in pos.items():
                a_.plot(px / ds, py / ds, "o", mfc="none", mec="k", ms=10)
                a_.text(px / ds + 8, py / ds + 8, name, fontsize=9)
            a_.set_xlim(a_.get_xlim()[::-1])       # east left
        else:
            px, py = pos["T2b"]
            h = int(30 / incr)
            x0, y0 = int(px), int(py)
            dd = d[x0 - h:x0 + h, y0 - h:y0 + h].T * 1e6
            lim2 = np.nanpercentile(np.abs(dd), 99)
            a_.imshow(dd, origin="lower", cmap="RdBu_r" if k == 3 else "gray_r",
                      vmin=-lim2 if k == 3 else -0.2 * lim2, vmax=lim2,
                      extent=[30, -30, -30, 30])
            a_.plot(0, 0, "+", color="orange", ms=14)
        a_.set_title(title + (f" (+/-{lim} uJy)" if lim else ""))
    fig.tight_layout()
    png = os.path.join(a.out, f"{a.tag}_diag.png")
    fig.savefig(png, dpi=90)
    json.dump({"rings_around_SgrA": rings, "pixel_arcsec": incr}, open(os.path.join(a.out, f"{a.tag}_diag.json"), "w"), indent=1)
    print(json.dumps(rings, indent=1))
    print("wrote", png)
    return 0


if __name__ == "__main__":
    sys.exit(main())
