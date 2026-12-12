"""Stokes I and V (circular polarization) of T2b and T2c from a calibrated VLA measurement set.

Written for project 19A-397 (PI Wharton; 3 GHz, A configuration, pointed near Sgr A*), but works for
any calibrated VLA MS whose target field covers the positions below.

Steps:
  1. inspect   list fields/spws, pick the target field and the S-band (2-4 GHz) spws
  2. split     target field only, corrected data, average to 10 s and 2 channels (keeps time and
               bandwidth smearing small at the ~3-4' offsets of T2b/T2c from the pointing)
  3. selfcal   phase-only self-calibration on the Stokes I model (rounds --solints; gaintype T)
  4. apcal     (optional step) amplitude+phase self-cal on top of the phase rounds, e.g.
               --steps apcal,image,measure --scales 0,6,20,60
     flagres   (optional step) flag residual outliers with rflag/tfcrop, e.g. --steps flagres,image,measure
  5. image     one tclean in Stokes I and V covering Sgr A*, T2b and T2c (6.4' field, 0.15" pixels,
               w-projection, uv > 10 klambda to suppress the Galactic Center's extended emission,
               auto-masking)
  6. measure   I, V, V/I and noise at T2b, T2c and Sgr A* (check: Sgr A* has |V|/I ~0.3%);
               writes results/vla/<name>_stokes.json and PNG cutouts

Usage (Ubuntu: source ~/casa-venv/bin/activate):
    python scripts/vla_stokes_v.py ~/vla/19A-397_2019_08_25.ms --name 19A-397_0825
    python scripts/vla_stokes_v.py ... --steps measure          # redo only the measurements
Options: --work ~/vla_work  --niter 20000  --threshold 25uJy  --imsize 2560 --cell 0.15arcsec
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TARGETS = {                                  # J2000
    "T2b": ("17h45m34.19s", "-29d03m36.8s"),  # = GCCR060 (VLA position, Zhao+2020)
    "T2c": ("17h45m23.02s", "-29d02m00.9s"),  # MeerKAT position (~1" error)
    "SgrA*": ("17h45m40.036s", "-29d00m28.17s"),
}
PHASECENTER = "J2000 17h45m31.5s -29d02m03s"  # middle of the three


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def hms_dms_to_rad(ra: str, dec: str) -> tuple[float, float]:
    import casatools
    qa = casatools.quanta()
    return qa.convert(qa.quantity(ra), "rad")["value"], qa.convert(qa.quantity(dec), "rad")["value"]


def sep_arcmin(a1, d1, a2, d2) -> float:
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(a1 - a2)
    return math.degrees(math.acos(min(1.0, max(-1.0, c)))) * 60


def inspect(ms: str, out_txt: str) -> tuple[str, str]:
    import casatools
    from casatasks import listobs
    listobs(vis=ms, listfile=out_txt, overwrite=True)
    msmd = casatools.msmetadata()
    msmd.open(ms)
    try:
        tgt = set(msmd.fieldsforintent("*OBSERVE_TARGET*"))
        t2b = hms_dms_to_rad(*TARGETS["T2b"])
        best = None
        for f in sorted(tgt):
            d = msmd.phasecenter(f)
            ra, de = d["m0"]["value"], d["m1"]["value"]
            off = sep_arcmin(ra, de, *t2b)
            log(f"  target field {f} {msmd.namesforfields(f)[0]}: {off:.2f}' from T2b")
            if best is None or off < best[1]:
                best = (f, off)
        if best is None:
            sys.exit("no OBSERVE_TARGET field found")
        field = best[0]
        spws = [s for s in msmd.spwsforfield(field) if 1.9e9 < msmd.meanfreq(s) < 4.1e9]
        if not spws:
            sys.exit("no S-band spw for the target field")
        log(f"  using field {field} ({msmd.namesforfields(field)[0]}), {len(spws)} S-band spws "
            f"{msmd.meanfreq(min(spws)) / 1e9:.2f}-{msmd.meanfreq(max(spws)) / 1e9:.2f} GHz")
        return str(field), ",".join(str(s) for s in spws)
    finally:
        msmd.close()


def do_split(ms: str, out: str, field: str, spw: str) -> None:
    import casatools
    from casatasks import split
    tb = casatools.table()
    tb.open(ms)
    col = "corrected" if "CORRECTED_DATA" in tb.colnames() else "data"
    tb.close()
    log(f"split: field {field}, spw {spw}, datacolumn {col}, 10 s, 2 channels ...")
    split(vis=ms, outputvis=out, field=field, spw=spw, datacolumn=col, timebin="10s", width=2,
          keepflags=False)


def clean_kw(args) -> dict:
    kw = dict(specmode="mfs", gridder="wproject", wprojplanes=-1, imsize=[args.imsize, args.imsize],
              cell=args.cell, phasecenter=PHASECENTER, weighting="briggs", robust=0.5,
              uvrange=args.uvrange, usemask="auto-multithresh", pblimit=0.1, interactive=False)
    if args.deconvolver == "mtmfs":
        kw.update(deconvolver="mtmfs", nterms=2, scales=[int(x) for x in args.scales.split(",")])
    else:
        kw.update(deconvolver="hogbom")
    return kw


def do_selfcal(vis: str, img: str, args) -> None:
    """Phase-only self-calibration on the Stokes I model (dominated by Sgr A* and Sgr A West).
    gaintype 'T' solves one phase for both polarizations, so R-L gain differences (Stokes V) are
    left exactly as the pipeline calibrated them."""
    import shutil
    from casatasks import applycal, gaincal, tclean
    solints = [x for x in args.solints.split(",") if x]
    tables = []
    for i, sol in enumerate(solints):
        name = f"{img}_sc{i}"
        for ext in (".image", ".model", ".residual", ".psf", ".pb", ".sumwt", ".mask"):
            for suf in ("", ".tt0", ".tt1", ".tt2"):
                shutil.rmtree(name + ext + suf, ignore_errors=True)
        log(f"selfcal round {i + 1}/{len(solints)}: Stokes I model (niter {args.sc_niter}) ...")
        tclean(vis=vis, imagename=name, stokes="I", niter=args.sc_niter, threshold=args.sc_threshold,
               savemodel="modelcolumn", **clean_kw(args))
        cal = f"{img}_sc{i}.pcal"
        shutil.rmtree(cal, ignore_errors=True)
        log(f"selfcal round {i + 1}: gaincal phase-only, solint {sol} ...")
        gaincal(vis=vis, caltable=cal, solint=sol, calmode="p", gaintype="T", refant=args.refant,
                minsnr=3, gaintable=list(tables))          # solve on top of the earlier rounds
        tables.append(cal)
        applycal(vis=vis, gaintable=list(tables), calwt=False, applymode="calonly")


def do_apcal(vis: str, img: str, args) -> None:
    """Amplitude + phase self-calibration on top of the earlier phase-only rounds.
    The v3 residual maps show radial spokes centred on Sgr A* (0.66 Jy, variable): errors that
    phase-only calibration cannot remove. gaintype 'T' scales both polarizations together, so V/I
    of every source is unchanged; if Sgr A* varies during the run the gains absorb it, which rescales
    faint sources by a few per cent at most (irrelevant for V/I)."""
    import glob
    import shutil
    from casatasks import applycal, gaincal, tclean
    pre = sorted(glob.glob(os.path.join(args.work, f"{args.name}_*_sc[0-9].pcal")))
    if not pre:
        sys.exit("apcal needs the phase self-cal tables from an earlier 'selfcal' step")
    log(f"apcal: phase tables {[os.path.basename(t) for t in pre]}")
    name = f"{img}_apmodel"
    for ext in (".image", ".model", ".residual", ".psf", ".pb", ".sumwt", ".mask"):
        for suf in ("", ".tt0", ".tt1", ".tt2"):
            shutil.rmtree(name + ext + suf, ignore_errors=True)
    log(f"apcal: fresh Stokes I model (niter {args.sc_niter}) ...")
    tclean(vis=vis, imagename=name, stokes="I", niter=args.sc_niter, threshold=args.sc_threshold,
           savemodel="modelcolumn", **clean_kw(args))
    cal = f"{img}_ap.gcal"
    shutil.rmtree(cal, ignore_errors=True)
    log(f"apcal: gaincal amplitude+phase, solint {args.ap_solint} ...")
    gaincal(vis=vis, caltable=cal, solint=args.ap_solint, calmode="ap", gaintype="T", refant=args.refant,
            minsnr=5, gaintable=pre)
    applycal(vis=vis, gaintable=pre + [cal], calwt=False, applymode="calonly")


def flag_residuals(vis: str) -> None:
    """Flag visibilities that the model cannot explain (residual = corrected - model).
    Regular parallel stripes in the image are the signature of a few bad visibilities (RFI or a bad
    baseline/time); rflag and tfcrop on the residuals catch those. Needs MODEL_DATA (from self-cal)."""
    from casatasks import flagdata
    def frac():
        s = flagdata(vis=vis, mode="summary")
        return 100.0 * s["flagged"] / s["total"]
    before = frac()
    log(f"flagging residual outliers (flagged before: {before:.2f} %) ...")
    flagdata(vis=vis, mode="rflag", datacolumn="residual", timedevscale=4.0, freqdevscale=4.0,
             action="apply", flagbackup=True)
    flagdata(vis=vis, mode="tfcrop", datacolumn="residual", timecutoff=4.0, freqcutoff=4.0,
             action="apply", flagbackup=False)
    log(f"flagged after: {frac():.2f} %")


def do_image(vis: str, imagename: str, args) -> None:
    import shutil
    from casatasks import tclean
    for ext in (".image", ".model", ".residual", ".psf", ".pb", ".sumwt", ".mask", ".image.pbcor"):
        for suf in ("", ".tt0", ".tt1", ".tt2"):
            shutil.rmtree(imagename + ext + suf, ignore_errors=True)
    log(f"tclean Stokes IV ({args.deconvolver}), {args.imsize} x {args.cell}, niter {args.niter} "
        f"(this is the long step) ...")
    tclean(vis=vis, imagename=imagename, stokes="IV", niter=args.niter, threshold=args.threshold,
           pbcor=True, savemodel="none", **clean_kw(args))


def plane(img: str, stokes_index: int) -> tuple[np.ndarray, object]:
    import casatools
    ia = casatools.image()
    ia.open(img)
    data = ia.getchunk()          # shape: (nx, ny, nstokes, nchan)
    cs = ia.coordsys()
    ia.close()
    return data[:, :, stokes_index, 0], cs


def measure(imagename: str, name: str, outdir: str) -> dict:
    import casatools
    qa = casatools.quanta()
    suf = ".tt0" if os.path.exists(imagename + ".image.tt0") else ""
    I, cs = plane(imagename + ".image" + suf, 0)
    V, _ = plane(imagename + ".image" + suf, 1)
    pb, _ = plane(imagename + ".pb" + suf, 0)
    ia = casatools.image()
    ia.open(imagename + ".image" + suf)
    beam = ia.restoringbeam()
    ia.close()
    if "beams" in beam:          # per-plane beams
        beam = beam["beams"]["*0"]["*0"]
    bmaj = qa.convert(beam["major"], "arcsec")["value"]
    bmin = qa.convert(beam["minor"], "arcsec")["value"]
    incr = abs(qa.convert(qa.quantity(cs.increment()["numeric"][0], "rad"), "arcsec")["value"])
    res = {"image": imagename, "beam_arcsec": [round(bmaj, 3), round(bmin, 3)], "targets": {}}
    for tname, (ra, dec) in TARGETS.items():
        wv = list(cs.referencevalue()["numeric"])           # fill stokes/freq with reference values
        wv[0] = qa.convert(qa.quantity(ra), "rad")["value"]
        wv[1] = qa.convert(qa.quantity(dec), "rad")["value"]
        pix = cs.topixel(wv)["numeric"]
        x0, y0 = int(round(pix[0])), int(round(pix[1]))
        if not (0 <= x0 < I.shape[0] and 0 <= y0 < I.shape[1]):
            res["targets"][tname] = {"note": "outside image"}
            continue
        r_src = max(2, int(math.ceil(1.5 / incr)))          # search 1.5" for the peak
        r_noise = int(15 / incr)                             # 30" box for the noise
        sl = np.s_[max(0, x0 - r_src):x0 + r_src + 1, max(0, y0 - r_src):y0 + r_src + 1]
        sub = I[sl]
        ix, iy = np.unravel_index(np.nanargmax(sub), sub.shape)
        xp, yp = sl[0].start + ix, sl[1].start + iy
        box = np.s_[max(0, x0 - r_noise):x0 + r_noise, max(0, y0 - r_noise):y0 + r_noise]
        mask = np.ones(I[box].shape, bool)
        cx, cy = x0 - box[0].start, y0 - box[1].start
        rex = int(3 / incr)
        mask[max(0, cx - rex):cx + rex, max(0, cy - rex):cy + rex] = False
        def rms(a):
            v = a[box][mask]
            v = v[np.isfinite(v)]
            return float(1.4826 * np.median(np.abs(v - np.median(v)))) if v.size else float("nan")
        g = float(pb[xp, yp])
        i_pk, v_pk = float(I[xp, yp]), float(V[xp, yp])
        si, sv = rms(I), rms(V)
        t = {"pb_gain": round(g, 3), "peak_offset_arcsec": round(math.hypot(xp - x0, yp - y0) * incr, 2),
             "I_uJy": round(i_pk / g * 1e6, 1), "I_rms_uJy": round(si / g * 1e6, 1),
             "V_uJy": round(v_pk / g * 1e6, 1), "V_rms_uJy": round(sv / g * 1e6, 1)}
        t["I_snr"] = round(i_pk / si, 1) if si > 0 else None
        t["V_snr"] = round(v_pk / sv, 1) if sv > 0 else None
        if i_pk > 3 * si:
            t["V_over_I_pct"] = round(100 * v_pk / i_pk, 2)
            t["V_over_I_err_pct"] = round(100 * sv / i_pk, 2)
            t["absV_over_I_3sigma_limit_pct"] = round(100 * (abs(v_pk) + 3 * sv) / i_pk, 2)
        res["targets"][tname] = t
        cut(I, V, x0, y0, int(10 / incr), incr, os.path.join(outdir, f"{name}_{tname}.png"), tname, t)
    return res


def cut(I, V, x0, y0, r, incr, path, title, t) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sl = np.s_[max(0, x0 - r):x0 + r, max(0, y0 - r):y0 + r]
    ext = [r * incr, -r * incr, -r * incr, r * incr]         # east to the left
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.4))
    for a, img, lab in ((ax[0], I, "Stokes I"), (ax[1], V, "Stokes V")):
        d = img[sl].T * 1e6
        lim = np.nanpercentile(np.abs(d), 99.5) or 1
        im = a.imshow(d, origin="lower", extent=ext, cmap="RdBu_r" if lab.endswith("V") else "gray_r",
                      vmin=-lim if lab.endswith("V") else -0.2 * lim, vmax=lim)
        a.plot(0, 0, "+", color="orange", ms=14)
        a.set_title(f"{title} {lab}")
        a.set_xlabel("RA offset (arcsec)")
        a.set_ylabel("Dec offset (arcsec)")
        fig.colorbar(im, ax=a, label="uJy/beam")
    txt = f"I = {t['I_uJy']} +/- {t['I_rms_uJy']} uJy, V = {t['V_uJy']} +/- {t['V_rms_uJy']} uJy"
    if "V_over_I_pct" in t:
        txt += f", V/I = {t['V_over_I_pct']} +/- {t['V_over_I_err_pct']} %"
    fig.suptitle(txt, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ms")
    ap.add_argument("--name", required=True, help="label for outputs, e.g. 19A-397_0825")
    ap.add_argument("--work", default=os.path.expanduser("~/vla_work"))
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "vla"))
    ap.add_argument("--steps", default="inspect,split,selfcal,image,measure")
    ap.add_argument("--imsize", type=int, default=2560)
    ap.add_argument("--cell", default="0.15arcsec")
    ap.add_argument("--niter", type=int, default=300000)
    ap.add_argument("--threshold", default="30uJy")
    ap.add_argument("--deconvolver", default="mtmfs", choices=["mtmfs", "hogbom"])
    ap.add_argument("--scales", default="0,6,20", help="multiscale sizes in pixels (mtmfs)")
    ap.add_argument("--uvrange", default=">10klambda")
    ap.add_argument("--solints", default="120s,30s", help="phase self-cal solution intervals ('' = none)")
    ap.add_argument("--sc-niter", type=int, default=100000)
    ap.add_argument("--sc-threshold", default="0.15mJy")
    ap.add_argument("--refant", default="ea10")
    ap.add_argument("--ap-solint", default="300s", help="amplitude+phase self-cal interval (apcal step)")
    ap.add_argument("--image-tag", default="IV", help="suffix of the image name (keeps earlier versions)")
    args = ap.parse_args()
    args.work, args.out = os.path.abspath(args.work), os.path.abspath(args.out)
    os.makedirs(args.work, exist_ok=True)
    os.makedirs(args.out, exist_ok=True)
    steps = set(args.steps.split(","))
    small = os.path.join(args.work, f"{args.name}_target.ms")
    img = os.path.join(args.work, f"{args.name}_{args.image_tag}")
    state_path = os.path.join(args.work, f"{args.name}_state.json")
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}
    if "inspect" in steps or ("split" in steps and "field" not in state):
        f, s = inspect(os.path.expanduser(args.ms), os.path.join(args.out, f"{args.name}_listobs.txt"))
        state.update(field=f, spw=s)
        json.dump(state, open(state_path, "w"))
    if "split" in steps:
        if os.path.exists(small):
            log(f"split: {small} exists, skipping (delete it to redo)")
        else:
            do_split(os.path.expanduser(args.ms), small, state["field"], state["spw"])
    if "selfcal" in steps and args.solints:
        do_selfcal(small, img, args)
    if "flagres" in steps:
        flag_residuals(small)
    if "apcal" in steps:
        do_apcal(small, img, args)
    if "image" in steps:
        do_image(small, img, args)
    if "measure" in steps:
        res = measure(img, f"{args.name}_{args.image_tag}", args.out)
        res["ms"] = args.ms
        path = os.path.join(args.out, f"{args.name}_{args.image_tag}_stokes.json")
        json.dump(res, open(path, "w"), indent=1)
        for k, v in res["targets"].items():
            log(f"  {k}: {v}")
        log(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
