# Galactic Center Pulsar Search

An independent search for pulsars near Sgr A*, using only public data, in two parts:

1. **Image-based selection:** compact, steep-spectrum radio sources in the public MeerKAT
   1.28 GHz Galactic Center mosaic (Heywood et al. 2022), checked against X-ray, infrared,
   optical and radio catalogues.
2. **Pulsation search** on the best candidate, **T2b** (= GCCR060 in Zhao, Morris & Goss 2020),
   in 80 minutes of public Parkes UWL data, with PRESTO and riptide.

Full results, numbers and reasoning: **[RESULTS.md](RESULTS.md)**.

## Summary of results (December 2026)

**T2b**, 17:45:34.19 -29:03:36.8 (J2000), 3.4' from Sgr A*:
- compact (unresolved at 4"), MeerKAT peak 0.95 mJy/beam at 1.28 GHz, spectral index
  -1.14 +/- 0.11 (about -1.4 out to 5.5 GHz, non-simultaneous)
- variable at 5.5 GHz (0.13 mJy in 2019, < 0.08 mJy in 2014; Zhao et al. 2020)
- not on a non-thermal filament; no X-ray (Chandra, 4.5 Ms), infrared, Gaia or SIMBAD counterpart
- estimated 7-17% chance of being a background galaxy

**Parkes search (P991 Gm1260-0727, 2019-03-21, 1953-4031 MHz, 80 min, T2b 1.4' off axis):**
no pulsar found.

| Search | Coverage | Result |
|---|---|---|
| FFT (PRESTO accelsearch, zmax 0) | DM 0-3000, 5,850 trials | only interference and noise |
| Acceleration (zmax 100) | DM 1000-2500 | two ~6-sigma candidates, both fail a split-half test |
| FFA (riptide) | periods 0.5-10 s | only interference and noise |
| Single pulses | widths up to 50 ms | no credible dispersed burst |

The pipeline was validated by injecting fake pulsars into the real data (5-140 ms and 1.2 s
pulsars at Galactic Center DMs were recovered; see RESULTS.md). The estimated sensitivity is
~30-90 uJy at 3 GHz for unscattered pulsars with P > 10 ms, against T2b's ~360 uJy
([results/flux_limit_T2b.png](results/flux_limit_T2b.png)). If T2b is a pulsar, it is most likely
a fast pulsar hidden by Galactic Center scattering, an extreme binary, intermittent, or weakly
pulsed. Circular polarization or high-frequency (X-band) observations would test this.

## Repository map

| Path | What |
|---|---|
| `pulsar_search/` | numpy-only library: FITS/WCS, source finder, selection, PSRFITS and SIGPROC I/O |
| `scripts/run_pipeline.py` | image-based candidate selection on the MeerKAT mosaic |
| `scripts/crossmatch_heasarc.py`, `vlass_forced_photometry.py`, `inspect_environment.py`, `false_positive_estimate.py` | counterpart checks, VLASS photometry, filament test, background-galaxy odds |
| `scripts/parkes_find_obs.py` | lists public Parkes search-mode observations near T2b |
| `scripts/parkes_stream_reduce.py` | streams Parkes data: download, shrink, append, delete (resumable) |
| `scripts/presto_search.py` | PRESTO search: FFT/acceleration, single-pulse, re-folds (WSL/Linux) |
| `scripts/ffa_search.py` | riptide FFA search for 0.5-10 s periods |
| `scripts/inject_pulsar.py` | plants fake pulsars and checks the candidate list |
| `scripts/flux_limit.py`, `scripts/fold_check.py` | sensitivity estimate; numpy fold with control folds |
| `results/` | candidate tables, figures, PRESTO candidate lists and folds (`results/presto/`) |
| `RESULTS.md` | full write-up of every step |
| `tests/` | self-tests on synthetic data (`python -m pytest tests`) |

## Part 1: image-based selection

**Why imaging:** interstellar scattering toward the Galactic Center smears pulses in time,
which hides pulsars from periodicity searches (see Perez et al. 2026, arXiv:2602.08922). It
blurs the image much less, so compact sources stay visible. In the Galactic bulge, selecting on
circular polarization found 9 pulsars from 16 candidates (Frail et al. 2024; Sengar et al. 2025),
but that survey does not cover the central ~1 degree, and the public Galactic Center mosaic has
no Stokes V. This project selects on **compactness + steep spectral index** only, which is
weaker, so the output is a shortlist to check, not a list of likely pulsars.

Data (put in `pulsar_data/`), from
https://archive-gw-1.kat.ac.za/public/repository/10.48479/fyst-hj47/index.html
- `MeerKAT_Galactic_Centre_1284MHz-StokesI.fits` (813 MB): required
- `MeerKAT_Galactic_Centre_alpha.fits` and `..._alpha-error.fits` (1.1 GB each)

```
pip install -r requirements.txt
python tests/test_pipeline.py        # self-test on synthetic data, no download needed
python scripts/run_pipeline.py       # real data -> results/
```

| Tier | Rule (edit `pulsar_search/config.py`) |
|---|---|
| 1 | compact (integrated/peak < 1.5) and confidently steep (alpha + 2 err <= -1.0) |
| 2 | compact and alpha <= -1.0 |
| 3 | compact, spectral index masked |
| rejected | extended, or flatter than -1.0 |

Caveats: Sgr A* and the magnetar blend at 4"; the 8" spectral-index map is coarser than the 4"
total-intensity map; background galaxies and filament knots can pass these cuts.

## Part 2: Parkes pulsation search

The data (~1 TB raw) are processed one file at a time on Windows (numpy only), then searched with
PRESTO in WSL/Ubuntu (`conda create -n presto -c conda-forge presto-pulsar`). Peak disk use is
~40 GB of raw files (with `--parallel 3`) plus a 39 GB reduced file.

```
# Windows: download and reduce (resumable; --parallel N downloads N files at once)
python scripts/parkes_stream_reduce.py --parallel 3

# WSL, in the PRESTO environment
F=pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil
python scripts/presto_search.py $F                                   # FFT search, DM 0-3000
python scripts/presto_search.py $F --zmax 100 --lodm 1000 --hidm 2500 # acceleration search
python scripts/ffa_search.py $F                                      # long periods (pip install riptide-ffa)
python scripts/presto_search.py $F --single-pulse                    # single pulses
python scripts/presto_search.py $F --watchlist watchlist.txt         # re-fold chosen candidates

# validation: plant fake pulsars and check they are found
python scripts/inject_pulsar.py make ~/presto_work/<stem>_ge2000.fil ~/presto_work_inj/injected.fil
python scripts/presto_search.py ~/presto_work_inj/injected.fil --work ~/presto_work_inj --out results/presto_inject --nfold 0
python scripts/inject_pulsar.py check ~/presto_work_inj/injected.truth.json results/presto_inject/candidates_z0.txt
```

`scripts/run_after_download.sh` chains the WSL steps and waits for the download to finish.
Folds from early test runs are kept locally in `results/presto/superseded/` (not in the repo).

## Data and credits

- MeerKAT Galactic Center mosaic: Heywood et al. 2022 (SARAO).
- Parkes data: CSIRO Data Access Portal (ATNF), project P991.
- VLA compact sources: Zhao, Morris & Goss 2020, ApJ 905, 173.
- Chandra: Zhu, Li & Morris 2018, ApJS 235, 26; Chandra Source Catalog.
- Software: PRESTO (Ransom), riptide (Morello et al.).
