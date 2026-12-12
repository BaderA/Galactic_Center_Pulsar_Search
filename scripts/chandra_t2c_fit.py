"""Stack per-observation spectra and fit in Sherpa; Fe-line sensitivity by simulation; light curve.
Run in the ciao env after chandra_t2c_extract.py:
    python scripts/chandra_t2c_fit.py               # T2c counterpart
    python scripts/chandra_t2c_fit.py --target nbr  # validation neighbour (compare with the catalogue fit)
Outputs in results/chandra_t2c/: fits_<target>.csv, fe_sims_<target>.csv, <target>_spectrum.png,
lightcurve_<target>.png, variability_<target>.json."""
import argparse, csv, glob, json, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from ciao_contrib.runtool import combine_spectra
from sherpa.astro import ui

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "results", "chandra_t2c")
ap = argparse.ArgumentParser()
ap.add_argument("--target", default="t2c", choices=["t2c", "nbr"])
ap.add_argument("--data", default=os.environ.get("CHANDRA_DATA", "/mnt/c/Users/alisa/chandra"))
ap.add_argument("--nsim", type=int, default=300)
ap.add_argument("--lc-only", action="store_true", help="only redo the light curve")
a = ap.parse_args()
rng = np.random.default_rng(20261212)
spec = os.path.join(a.data, f"spec_{a.target}")
label = {"t2c": "T2c counterpart 2CXO J174523.0-290159", "nbr": "neighbour 2CXO J174523.1-290204"}[a.target]

with open(os.path.join(RES, f"extract_summary_{a.target}.csv")) as f:
    rows = list(csv.DictReader(f))
if not a.lc_only:
    # ---------- 1. stack ----------
    with open(os.path.join(RES, f"extract_summary_{a.target}.csv")) as f:
        rows = list(csv.DictReader(f))
    pis = [os.path.join(spec, r["obsid"] + ".pi") for r in rows if os.path.exists(os.path.join(spec, r["obsid"] + ".pi"))]
    lst = os.path.join(spec, "stack_list.txt"); open(lst, "w").write("\n".join(pis) + "\n")
    root = os.path.join(spec, "stack")
    combine_spectra(src_spectra=f"@{lst}", outroot=root, bscale_method="asca", clobber=True)
    print(f"stacked {len(pis)} spectra -> {root}_src.pi")

    # ---------- 2. fits ----------
    ui.clean()
    ui.set_xsabund("wilm"); ui.set_xsxsect("vern")
    ui.load_pha(1, root + "_src.pi")
    ui.set_stat("wstat"); ui.set_method("levmar")
    ui.notice(2.0, 8.0)
    ui.set_conf_opt("sigma", 1.6449)   # 90% intervals
    d = ui.get_data(1); b = ui.get_bkg(1)
    ratio = d.backscal * d.exposure / (b.backscal * b.exposure)
    mask = d.mask if d.mask is not True else np.ones_like(d.counts, bool)
    n_src = int(d.counts[mask].sum()); n_bkg = int(b.counts[mask].sum())
    print(f"2-8 keV: {n_src} counts in source aperture, {n_bkg} in background (scale {np.mean(ratio):.4f}) -> net {n_src - np.mean(ratio)*n_bkg:.1f}; exposure {d.exposure/1e6:.2f} Ms")

    abs1 = ui.create_model_component("xstbabs", "abs1"); abs1.nH = 10; abs1.nH.max = 200
    pl = ui.create_model_component("xspowerlaw", "pl"); pl.PhoIndex = 1.5; pl.PhoIndex.min = -3; pl.PhoIndex.max = 5
    g = ui.create_model_component("xsgaussian", "g"); g.LineE = 6.7; g.Sigma = 0.05; ui.freeze(g.LineE, g.Sigma)
    g.norm = 0; g.norm.min = 0
    apec = ui.create_model_component("xsapec", "apec"); apec.kT = 8; apec.kT.max = 64; apec.Abundanc = 1

    def run(name, expr, pars):
        ui.set_source(1, expr)
        ui.fit(1)
        st = ui.get_fit_results().statval
        out = dict(target=a.target, model=name, wstat=round(st, 2), dof=ui.get_fit_results().dof)
        try:
            ui.conf(1, *pars)
            cr = ui.get_conf_results()
            for p, v, lo, hi in zip(cr.parnames, cr.parvals, cr.parmins, cr.parmaxes):
                k = p.split(".")[1]
                out[k] = v; out[k + "_lo90"] = None if lo is None else v + lo; out[k + "_hi90"] = None if hi is None else v + hi
        except Exception as e:
            print(name, "conf failed:", e)
        out["flux_2_8_obs"] = ui.calc_energy_flux(2, 8, id=1)
        nh = abs1.nH.val; abs1.nH = 0
        out["flux_2_8_unabs"] = ui.calc_energy_flux(2, 8, id=1); abs1.nH = nh
        return out

    results = []
    results.append(run("tbabs*powerlaw", abs1 * pl, [abs1.nH, pl.PhoIndex]))
    best_pl = dict(nH=abs1.nH.val, PhoIndex=pl.PhoIndex.val, norm=pl.norm.val)
    st_pl = results[-1]["wstat"]
    r_apec = run("tbabs*apec(Z free)", abs1 * apec, [abs1.nH, apec.kT]); results.append(r_apec)
    ui.thaw(apec.Abundanc); apec.Abundanc.max = 5   # hard limit of xsapec
    r_apecz = run("tbabs*apec(Z free)", abs1 * apec, [abs1.nH, apec.kT, apec.Abundanc]); results[-1] = r_apecz
    ui.freeze(apec.Abundanc)
    abs1.nH, pl.PhoIndex, pl.norm = best_pl["nH"], best_pl["PhoIndex"], best_pl["norm"]
    r_g = run("tbabs*(powerlaw+gauss6.7)", abs1 * (pl + g), [g.norm])
    ew = ui.eqwidth(pl, pl + g) if g.norm.val > 0 else 0.0
    gn_hi = r_g.get("norm_hi90")
    saved = g.norm.val
    if gn_hi:
        g.norm = gn_hi; ew_hi = ui.eqwidth(pl, pl + g); g.norm = saved
    else:
        ew_hi = None
    r_g.update(fe_ew_keV=ew, fe_ew_hi90_keV=ew_hi, dstat_vs_pl=round(st_pl - r_g["wstat"], 2))
    results.append(r_g)
    for r in results:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    keys = sorted({k for r in results for k in r}, key=lambda k: (k not in ("target", "model"), k))
    with open(os.path.join(RES, f"fits_{a.target}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator="\n"); w.writeheader(); w.writerows(results)

    # ---------- 3. spectrum figure ----------
    ui.set_source(1, abs1 * (pl + g)); ui.fit(1)
    ui.subtract(1); ui.group_counts(1, 8)   # display only; fits above used unbinned wstat
    fp = ui.get_fit_plot(1)
    dp, mp = fp.dataplot, fp.modelplot
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(6.4, 5.2), sharex=True, gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05))
    ax.errorbar(dp.x, dp.y, xerr=dp.xerr / 2 if dp.xerr is not None else None, yerr=dp.yerr, fmt="o", ms=3, color="0.15", lw=1, label="stacked data, background-subtracted (≥8 counts/bin)")
    ax.step(mp.xlo, mp.y, where="post", color="#1f77b4", lw=1.5, label="absorbed power law + 6.7 keV Gaussian")
    ax.axvline(6.7, color="0.6", ls=":", lw=1)
    ax.set_ylabel("counts s$^{-1}$ keV$^{-1}$"); ax.set_yscale("log"); ax.legend(frameon=False, fontsize=8)
    ax.set_title(f"{label}: {d.exposure/1e6:.2f} Ms, {len(pis)} obs", fontsize=9)
    res = ui.get_resid_plot(1)
    axr.errorbar(res.x, res.y, yerr=res.yerr, fmt="o", ms=3, color="0.15", lw=1); axr.axhline(0, color="0.5", lw=1)
    axr.set_xlabel("energy (keV)"); axr.set_ylabel("data − model"); axr.set_xlim(2, 8)
    # Methods:
    # 1. Per-observation spectra from specextract (2" source circle, 4-15" background annulus with sources masked).
    # 2. Stacked with combine_spectra; background subtracted only for display.
    # 3. Fitted 2-8 keV unbinned with W-statistic: tbabs*(powerlaw + Gaussian fixed at 6.7 keV, sigma 0.05 keV).
    # 4. Display binning: at least 8 counts per bin; residuals in data units.
    fig.savefig(os.path.join(RES, f"{a.target}_spectrum.png"), dpi=200, bbox_inches="tight"); plt.close(fig)
    ui.ungroup(1); ui.unsubtract(1)

    # ---------- 4. Fe-line sensitivity simulations ----------
    ui.set_source(1, abs1 * (pl + g))
    abs1.nH, pl.PhoIndex, pl.norm = best_pl["nH"], best_pl["PhoIndex"], best_pl["norm"]
    g.norm = 1e-6
    ew_per_norm = ui.eqwidth(pl, pl + g) / 1e-6
    obs_src, obs_bkg = d.counts.copy(), b.counts.copy()
    bkg_mean = obs_bkg.astype(float)
    sims = []
    for ew_true in [0.0, 0.15, 0.3, 0.5, 1.0]:
        g.norm = ew_true / ew_per_norm if ew_true else 0.0
        ui.freeze(abs1, pl, g)
        mu_src = d.eval_model(ui.get_model(1))   # expected source counts per channel
        ui.thaw(abs1.nH, pl.PhoIndex, pl.norm, g.norm); ui.freeze(g.LineE, g.Sigma)
        det = 0; ews = []
        for i in range(a.nsim):
            d.counts = rng.poisson(mu_src + bkg_mean * ratio).astype(float)
            b.counts = rng.poisson(bkg_mean).astype(float)
            abs1.nH, pl.PhoIndex, pl.norm, g.norm = best_pl["nH"], best_pl["PhoIndex"], best_pl["norm"], 0.0
            ui.freeze(g.norm); ui.fit(1); s0 = ui.get_fit_results().statval
            ui.thaw(g.norm); g.norm = max(ew_true / ew_per_norm, 1e-7); ui.fit(1); s1 = ui.get_fit_results().statval
            dst = s0 - s1
            det += dst > 2.71
            ews.append(ui.eqwidth(pl, pl + g))
        sims.append(dict(ew_true_keV=ew_true, nsim=a.nsim, frac_dstat_gt_2p71=det / a.nsim,
                         ew_fit_median=float(np.median(ews)), ew_fit_p05=float(np.percentile(ews, 5)), ew_fit_p95=float(np.percentile(ews, 95))))
        print(sims[-1], flush=True)
    d.counts, b.counts = obs_src, obs_bkg
    with open(os.path.join(RES, f"fe_sims_{a.target}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sims[0]), lineterminator="\n"); w.writeheader(); w.writerows(sims)

# ---------- 5. light curve / variability ----------
T = np.array([float(r["livetime"]) for r in rows]); S = np.array([int(r["src_2_8"]) for r in rows])
B = np.array([int(r["bkg_2_8"]) for r in rows]); R = np.array([float(r["backscal_ratio"]) for r in rows])
mjd = 50814.0 + np.array([float(r["tstart"]) for r in rows]) / 86400.0   # Chandra MJDREF
def nll(rate):  # Poisson, source rate common to all obs, background fixed at scaled observed
    mu = rate * T + B * R
    return -(stats.poisson.logpmf(S, mu)).sum()
grid = np.linspace(0, 3 * max(S.sum() - (B * R).sum(), 1) / T.sum(), 4000)
rc = grid[np.argmin([nll(x) for x in grid])]
sat = -(stats.poisson.logpmf(S, np.maximum(S, B * R))).sum()   # each obs at its own best (rate>=0)
lr = 2 * (nll(rc) - sat); dof = len(S) - 1
var = dict(target=a.target, n_obs=int(len(S)), const_rate_cts_per_Ms=rc * 1e6, lr_stat=lr, dof=dof,
           p_constant=float(stats.chi2.sf(lr, dof)), note="LR test vs per-observation rates; background held at scaled observed counts; vignetting differences ignored (theta 3.7-8.7')")
print(var)
json.dump(var, open(os.path.join(RES, f"variability_{a.target}.json"), "w"), indent=2)
net = S - B * R
lo = np.array([stats.chi2.ppf(0.1587, 2 * s) / 2 if s > 0 else 0 for s in S]); hi = stats.chi2.ppf(0.8413, 2 * (S + 1)) / 2
fig, ax = plt.subplots(figsize=(6.4, 3.0))
ax.errorbar(mjd, net / T * 1e6, yerr=[(S - lo) / T * 1e6, (hi - S) / T * 1e6], fmt="o", ms=3, color="0.15", lw=1)
ax.axhline(rc * 1e6, color="#1f77b4", lw=1.2, label=f"constant rate, p = {var['p_constant']:.2f}")
ax.set_xlabel("MJD"); ax.set_ylabel("net counts per Ms (2–8 keV)"); ax.legend(frameon=False, fontsize=8)
ax.set_title(label, fontsize=9)
# Methods:
# 1. Counts in the 2" source circle and background annulus per observation, 2-8 keV.
# 2. Net rate = (source - scaled background) / livetime; error bars are 1-sigma Gehrels Poisson limits on source counts.
# 3. Constant-rate model fitted by Poisson likelihood with background fixed; compared with per-observation rates (likelihood ratio, chi-square).
# 4. Effective-area differences between pointings are ignored.
fig.savefig(os.path.join(RES, f"lightcurve_{a.target}.png"), dpi=200, bbox_inches="tight"); plt.close(fig)
print("DONE")
