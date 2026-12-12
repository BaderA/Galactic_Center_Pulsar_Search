"""Peel Sgr A* scan by scan, then image small fields around T2b and T2c in Stokes I and V.

Why: in 19A-397 each pointing is only eight 5-minute snapshots, so the point-spread function has strong
radial sidelobes, and Sgr A* (0.66 Jy, variable) cannot be fitted by one sky model for all snapshots.
The leftover spokes (~1/4,000 of Sgr A*) swamp T2b and T2c (see RESULTS.md, v1-v4). Peeling gives
Sgr A* its own gains for every solution interval and subtracts it, leaving the faint field.

Steps (on the self-calibrated working copy from vla_stokes_v.py, e.g. after its v4 run):
  1. models   from the final full-field model (<name>_<model-tag>.model.tt0/.tt1, Stokes IV) make
              "rest" (everything except a 2" disk on Sgr A* and 5" disks on T2b/T2c, so the targets
              stay in the data) and "sgra" (only the 2" disk on Sgr A*)
  2. rest     predict "rest" into MODEL_DATA, subtract it (uvsub), split -> <name>_peel1.ms
  3. peel     predict "sgra" into peel1, solve amplitude+phase gains per polarization toward Sgr A*
              (solint --peel-solint, baselines > 10 klambda), apply, subtract, split -> peel2;
              apply the inverted gains to peel2 so the rest of the field is back on the original
              calibration (data - g * M_sgra)
  4. image    Stokes IV, small fields (90") centred on T2b and on T2c, mtmfs, shallow clean
  5. measure  same measurement as vla_stokes_v.py -> results/vla/<name>_peel_stokes.json + cutouts

Usage (Ubuntu: source ~/casa-venv/bin/activate):
    python scripts/vla_peel_sgra.py --name 19A-397_0825 --model-tag v4
    python scripts/vla_peel_sgra.py --name 19A-397_0825 --model-tag v4 --steps image,measure
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import shutil
import sys
import types

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vla_stokes_v as vs  # noqa: E402

log = vs.log


def copy_products(src: str, dst: str) -> None:
    """Copy every CASA image product src.* (model, psf, pb, sumwt, weight) to dst.*"""
    for p in glob.glob(src + ".*"):
        ext = p[len(src):]
        if ext.startswith((".image", ".residual", ".mask")):
            continue
        out = dst + ext
        shutil.rmtree(out, ignore_errors=True)
        shutil.copytree(p, out)


def edit_model(base: str, keep_inside: bool, disks: list[tuple[str, str, float]]) -> None:
    """Zero model pixels outside (keep_inside) or inside (not keep_inside) the given disks."""
    import casatools
    qa = casatools.quanta()
    for mp in sorted(glob.glob(base + ".model*")):
        ia = casatools.image()
        ia.open(mp)
        d = ia.getchunk()
        cs = ia.coordsys()
        incr = abs(cs.increment()["numeric"][0]) * 206264.806
        nx, ny = d.shape[:2]
        xx, yy = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
        inside = np.zeros((nx, ny), bool)
        for ra, dec, r in disks:
            wv = list(cs.referencevalue()["numeric"])
            wv[0] = qa.convert(qa.quantity(ra), "rad")["value"]
            wv[1] = qa.convert(qa.quantity(dec), "rad")["value"]
            px, py = cs.topixel(wv)["numeric"][:2]
            inside |= np.hypot(xx - px, yy - py) * incr <= r
        mask = ~inside if keep_inside else inside
        d[mask, ...] = 0.0
        ia.putchunk(d)
        ia.close()
        log(f"  {os.path.basename(mp)}: total {d.sum():.4f} Jy-ish after edit")


def predict(vis: str, base: str, args) -> None:
    from casatasks import tclean
    kw = vs.clean_kw(args)
    tclean(vis=vis, imagename=base, stokes="IV", niter=0, calcres=False, calcpsf=False,
           savemodel="modelcolumn", **kw)


def invert_table(src: str, dst: str) -> None:
    import casatools
    shutil.rmtree(dst, ignore_errors=True)
    shutil.copytree(src, dst)
    tb = casatools.table()
    tb.open(dst, nomodify=False)
    g = tb.getcol("CPARAM")
    f = tb.getcol("FLAG")
    ok = (np.abs(g) > 0) & ~f
    g[ok] = 1.0 / g[ok]
    tb.putcol("CPARAM", g)
    tb.close()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True)
    ap.add_argument("--model-tag", default="v4")
    ap.add_argument("--work", default=os.path.expanduser("~/vla_work"))
    ap.add_argument("--out", default=os.path.join(vs.ROOT, "results", "vla"))
    ap.add_argument("--steps", default="models,rest,peel,image,measure")
    ap.add_argument("--peel-solint", default="60s")
    ap.add_argument("--refant", default="ea10")
    ap.add_argument("--imsize", type=int, default=2560)          # must match the model image
    ap.add_argument("--cell", default="0.15arcsec")
    ap.add_argument("--uvrange", default=">10klambda")
    ap.add_argument("--small-imsize", type=int, default=600)
    ap.add_argument("--niter", type=int, default=20000)
    ap.add_argument("--threshold", default="20uJy")
    a = ap.parse_args()
    steps = set(a.steps.split(","))
    w = os.path.abspath(a.work)
    full = types.SimpleNamespace(imsize=a.imsize, cell=a.cell, uvrange=a.uvrange, deconvolver="mtmfs",
                                 scales="0,6,20")
    src = os.path.join(w, f"{a.name}_{a.model_tag}")
    vis0 = os.path.join(w, f"{a.name}_target.ms")
    rest, sgra = src + "_rest", src + "_sgra"
    peel1, peel2 = os.path.join(w, f"{a.name}_peel1.ms"), os.path.join(w, f"{a.name}_peel2.ms")
    gcal = os.path.join(w, f"{a.name}_sgra.gcal")
    S, B, C = vs.TARGETS["SgrA*"], vs.TARGETS["T2b"], vs.TARGETS["T2c"]
    from casatasks import applycal, gaincal, split, tclean, uvsub

    if "models" in steps:
        if not glob.glob(src + ".model*"):
            sys.exit(f"no model images {src}.model*")
        log("models: rest (Sgr A*, T2b, T2c removed) and sgra (Sgr A* only)")
        copy_products(src, rest)
        edit_model(rest, keep_inside=False, disks=[(S[0], S[1], 2.0), (B[0], B[1], 5.0), (C[0], C[1], 5.0)])
        copy_products(src, sgra)
        edit_model(sgra, keep_inside=True, disks=[(S[0], S[1], 2.0)])
    if "rest" in steps:
        log("rest: predict and subtract the rest of the field ...")
        predict(vis0, rest, full)
        uvsub(vis=vis0)
        shutil.rmtree(peel1, ignore_errors=True)
        split(vis=vis0, outputvis=peel1, datacolumn="corrected", keepflags=True)
        uvsub(vis=vis0, reverse=True)                     # leave the working copy as it was
    if "peel" in steps:
        log(f"peel: Sgr A* gains per {a.peel_solint}, per polarization ...")
        predict(peel1, sgra, full)
        shutil.rmtree(gcal, ignore_errors=True)
        gaincal(vis=peel1, caltable=gcal, solint=a.peel_solint, calmode="ap", gaintype="G",
                refant=a.refant, uvrange=a.uvrange, minsnr=5)
        applycal(vis=peel1, gaintable=[gcal], calwt=False, applymode="calonly")
        uvsub(vis=peel1)                                  # CORRECTED = DATA/g - M_sgra
        shutil.rmtree(peel2, ignore_errors=True)
        split(vis=peel1, outputvis=peel2, datacolumn="corrected", keepflags=True)
        invert_table(gcal, gcal + ".inv")
        applycal(vis=peel2, gaintable=[gcal + ".inv"], calwt=False, applymode="calonly")  # -> DATA - g*M
        log("peel: done")
    results = {}
    for tname, (ra, dec) in (("T2b", B), ("T2c", C)):
        img = os.path.join(w, f"{a.name}_peel_{tname}")
        small = types.SimpleNamespace(imsize=a.small_imsize, cell=a.cell, uvrange=a.uvrange,
                                      deconvolver="mtmfs", scales="0,6,20")
        if "image" in steps:
            for p in glob.glob(img + ".*"):
                shutil.rmtree(p, ignore_errors=True)
            log(f"image: {tname}, {a.small_imsize} px around the target ...")
            kw = vs.clean_kw(small)
            kw["phasecenter"] = f"J2000 {ra} {dec}"
            tclean(vis=peel2, imagename=img, stokes="IV", niter=a.niter, threshold=a.threshold,
                   pbcor=True, savemodel="none", **kw)
        if "measure" in steps:
            r = vs.measure(img, f"{a.name}_peel_{tname}", a.out)
            results[tname] = r["targets"].get(tname, {})
            results.setdefault("beams", {})[tname] = r["beam_arcsec"]
    if "measure" in steps:
        path = os.path.join(a.out, f"{a.name}_peel_stokes.json")
        json.dump(results, open(path, "w"), indent=1)
        for k, v in results.items():
            log(f"  {k}: {v}")
        log(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
