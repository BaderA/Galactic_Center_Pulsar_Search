# Galactic Center Pulsar Search

A search for pulsars near Sgr A* in two parts:
1. **Image-based selection:** compact, steep-spectrum sources in the MeerKAT mosaic (below).
2. **Pulsation search:** public Parkes UWL data on the best candidate (T2b), searched with
   PRESTO (acceleration, FFA and single-pulse searches) and checked with injected test pulsars
   (see [Parkes pulsation search](#parkes-pulsation-search-on-t2b-streaming)).

## Image-based selection

Find compact, steep-spectrum radio sources near Sgr A* in the public MeerKAT
1.28 GHz Galactic Center mosaic (Heywood et al. 2022). These sources are
candidates for targeted high-frequency pulsation searches.

**Why imaging:** interstellar scattering toward the Galactic Center smears pulses
in time, which hides pulsars from periodicity searches (see Perez et al. 2026,
arXiv:2602.08922). It blurs the image much less, so compact sources stay visible
in images. In the Galactic bulge, the same idea selected on circular polarization
found 9 pulsars from 16 candidates (Frail et al. 2024; Sengar et al. 2025). The
public Galactic Center mosaic has no Stokes V, so this project selects on
**compactness + steep spectral index** only. That's weaker, so treat the output
as a shortlist to check, not a list of likely pulsars.

## Data (put in `pulsar_data/`)
From https://archive-gw-1.kat.ac.za/public/repository/10.48479/fyst-hj47/index.html
- `MeerKAT_Galactic_Centre_1284MHz-StokesI.fits` (813 MB): required
- `MeerKAT_Galactic_Centre_alpha.fits` (1.1 GB): spectral index, 8" resolution
- `MeerKAT_Galactic_Centre_alpha-error.fits` (1.1 GB): its uncertainty

## Run
```
pip install -r requirements.txt
python tests/test_pipeline.py        # self-test on synthetic data, no download needed
python scripts/run_pipeline.py       # real data -> results/
```
Options: `--half-width 6` (arcmin around Sgr A*), `--snr 5`, `--no-plot`.

## Outputs (`results/`)
- `candidates.csv`: one row per compact source: position, local S/N, peak and
  integrated flux, compactness, spectral index, distance from Sgr A*, whether it
  falls in the Breakthrough Listen deep beam (1.4') or bulge (8'), and a tier.
- `candidates_map.png`: the cutout with tiers marked and the BL beams drawn.
- `cutout_*.fits`: small FITS cutouts of the three maps.

## How candidates are tiered (edit `pulsar_search/config.py`)
| Tier | Rule |
|---|---|
| 1 | compact (integrated/peak < 1.5) and confidently steep (alpha + 2·err <= -1.0) |
| 2 | compact and alpha <= -1.0 |
| 3 | compact, spectral index masked (fit too uncertain) |
| rejected | extended, or flatter than -1.0 |

## How it works
- `pulsar_search/fits_io.py`: numpy-only FITS reader/writer (memory-mapped, so
  the 1 GB files aren't loaded) plus SIN/TAN WCS for equatorial or Galactic axes.
- `pulsar_search/sources.py`: tests every local maximum against its own annulus,
  with a fitted plane removed first so the Galactic Center's bright diffuse
  emission doesn't count as noise.
- `pulsar_search/select.py`: looks up the spectral index, applies the tiers, and
  flags known sources.

## Caveats
- At 4" resolution, Sgr A* and the magnetar (2.4" apart) are a single blend.
- Background galaxies and steep-spectrum knots in filaments can pass these cuts.
  Circular polarization (Stokes V) is the cut that removes most of them, and it
  would need reprocessing the raw MeerKAT data (SARAO archive).
- The spectral index map is 8", coarser than the 4" Stokes I map, so nearby
  sources can share one alpha value.

## Parkes pulsation search on T2b (streaming)
Public Parkes data 1.4' from T2b: P991 pointing Gm1260-0727, UWL 0.7-4.0 GHz, 2019-03-21,
82 files x 12.3 GB (~1 TB, 80 min). Too big to keep, so it is processed one file at a time:
download -> shrink to 2048 channels x 256 us (8-bit) -> append to one filterbank -> delete.
```
python tests/test_parkes_pipeline.py                       # offline self-test (fake pulsar)
python scripts/parkes_stream_reduce.py --max-files 10      # test: ~10 min of data, ~4.7 GB output
python scripts/fold_check.py pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil \
    --dm 1778 --period 3.767 --dp 0.015 --fmin 2000        # check with the GC magnetar (if it was on)
python scripts/parkes_stream_reduce.py                     # all 82 files, ~38 GB output; resumable
```
Disk use stays below ~25 GB of raw data at any time (at most two files: one processing, one
downloading). Progress is kept in pulsar_data/parkes/state.json; rerun the same command to resume.
The period search itself (dedispersion over many DMs, acceleration search) is done with PRESTO
on the reduced file (Linux/WSL).
