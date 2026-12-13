# First run: 2026-11-30

Data: MeerKAT 1.28 GHz Galactic Center mosaic (Heywood et al. 2022), 12' x 12' cutout
centered on Sgr A* (657 x 657 px, 1.1"/px, 4" beam).

## Sanity checks
- Sgr A* recovered 0.6" from its catalog position, spectral index +0.29 (flat, as expected).
  The magnetar SGR J1745-2900 is blended with it at this resolution.

## Counts
122 sources above 5 sigma (local) -> 102 extended, 13 flat-spectrum, **7 candidates**.

| Tier | RA, Dec (J2000) | From Sgr A* | Peak (mJy/beam) | alpha | R | Notes |
|---|---|---|---|---|---|---|
| 1 | 17:45:57.64 -29:04:25.8 | 5.5' | 0.54 | -2.53 +/- 0.40 | 1.13 | clean, isolated blob |
| 2 | 17:45:35.69 -29:02:47.3 | 2.5' | 1.20 | -1.16 +/- 0.09 | 1.32 | inside BL 8' bulge; faint on bright background |
| 2 | 17:45:34.19 -29:03:36.8 | 3.4' | 0.95 | -1.14 +/- 0.11 | 1.05 | inside BL 8' bulge; clear point source |
| 2 | 17:45:23.02 -29:02:00.9 | 4.0' | 1.05 | -1.06 +/- 0.12 | 1.45 | near a filament |
| 3 | 17:45:36.45 -29:05:43.3 | 5.3' | 0.34 | masked | 1.37 | not visible in stamp; next to a bright source, likely an artifact |
| 3 | 17:45:21.05 -28:54:44.2 | 7.1' | 0.51 | masked | 1.19 | clear point source |
| 3 | 17:46:03.12 -29:05:38.7 | 7.2' | 0.23 | masked | 1.34 | faint, noisy field |

## Main limitation found
Rough 5-sigma detection limits (bright extended emission dominates near the center):
- inside the BL deep beam (< 42" of Sgr A*): ~30 mJy/beam
- 42"-2': ~10 mJy/beam
- 2'-4': ~3 mJy/beam
- 4'-6': ~1 mJy/beam

The BL 8.2 ms candidate (0.007 mJy at X-band) would be about 0.2 mJy at 1.28 GHz for a typical
spectrum (alpha = -1.6): roughly 100x below what this image can detect in that beam. These images
can't confirm or rule it out. Probing the inner arcminute needs higher resolution and higher
frequency (e.g. VLA A-configuration at 5-10 GHz), where Sgr A West is resolved out and fainter.

## Cross-match (2026-11-30)
Catalogs: ATNF pulsars and Chandra Source Catalog (CSC) / 4XMM via NASA HEASARC; VLA 5.5 GHz
compact variables and transients from Zhao, Morris & Goss 2020 (110 sources, 0.4" resolution).

| Cand. | Known pulsar | Chandra (CSC) within ~3" | VLA (Zhao+2020) | Verdict |
|---|---|---|---|---|
| T1 17:45:57.64 -29:04:25.8 | none | 2CXO J174557.0-290426, ~1.7" but only 2.6 sigma, and its catalog position is ambiguous | none | possible weak X-ray match |
| T2a 17:45:35.69 -29:02:47.3 | none | 3 sources within 6"; nearest 2.8" | none | crowded, no clear match |
| **T2b 17:45:34.19 -29:03:36.8** | none | none | **GCCR060 at 1.1"**: 0.13 mJy at 5.5 GHz in 2019, <0.08 and <0.09 in 2014 | **best candidate**: compact, steep (MeerKAT alpha -1.14; ~-1.4 between 1.28 and 5.5 GHz, non-simultaneous) and **variable**, no X-ray counterpart |
| T2c 17:45:23.02 -29:02:00.9 | none | 2CXO J174523.0-290159 at 1.7" | none | X-ray match (~7% chance coincidence) |
| T3a 17:45:36.45 -29:05:43.3 | none | 2CXO J174536.4-290545 at 2.8" | none | likely image artifact anyway |
| T3b 17:45:21.05 -28:54:44.2 | none | nearest 4.7" | none | no match |
| T3c 17:46:03.12 -29:05:38.7 | none | nearest 5.2" | none | no match |

Notes
- No ATNF pulsar lies inside the 6' cutout apart from the magnetar. The nearest known GC pulsars
  (J1745-2910, J1745-2912, J1746-2850, J1746-2849, J1746-2856) are 10-15' away.
- Chance coincidence: ~3,500 CSC sources within 6' of Sgr A*, so ~10% of random positions have
  one within 2". Expect ~1 false X-ray match among 7 candidates.
- Zhao+2020 lists only variables and transients, so "no match" doesn't mean nothing is there.
- Hyman et al. 2019 (ApJ 876, 20), 7 steep-spectrum candidates from 320 MHz VLA + 5.5 GHz:
  C1742-2722, C1744-3121, C1745-2732, C1748-2827, C1750-2928, C1753-2853, C1753-2755.
  All lie 0.9-1.8 deg from Sgr A*, far outside our 6' cutout: **no overlap**. Their GBT
  follow-up at 1.5-6 GHz found no pulsations.
- Zhao, Morris & Goss 2022 (arXiv:2202.05300), 64 hyper-compact sources (HCRs) at 33/44.6 GHz,
  38 of them steep-spectrum: all within 13" of Sgr A*, while our nearest candidate is 2.5' away:
  **no overlap**. Note: all 64 lie **inside the BL deep-pointing beam** (42" radius), where
  MeerKAT's 4" beam blends everything into Sgr A* / Sgr A West. If the BL 8.2 ms candidate is
  real, the steep-spectrum HCRs are the natural sources to test it against. Only VLA-class
  resolution can separate them.

### Extra catalogs (2026-11-30, via the CfA VizieR mirror; CDS Strasbourg offline)
- **VLASS epoch 1, 3 GHz (Gordon+2021, J/ApJS/255/30):** no component within 10" of any
  candidate. Not constraining: for these spectra the expected 3 GHz flux is ~0.06-0.4 mJy, below
  what the Quick Look catalog reliably detects (~1 mJy), especially in the bright GC field.
  Forced photometry on the VLASS images (several epochs) would be the real test.
- **Lazio & Cordes 2008 (2LC, 1.4/5 GHz):** 6 sources within 10' of Sgr A*, all > 8 mJy, none
  at our positions.
- **Nord+2004 (330 MHz):** not available on the mirror; retry when CDS is back.
- **Muno+2009 Chandra GC catalog:**
  - T2c: CXOGC 174523.0-290159 at 1.4". Hard (2-8 keV only, ~60 net counts), so it's
    absorbed, consistent with being at GC distance. Confirms the CSC match.
  - T2a: CXOGC 174535.9-290246 at 2.9" (hard).
  - T3a: CXOGC 174536.4-290545 at 2.4" (bright, 174 net hard counts).
  - T1, T2b, T3b, T3c: none.
- **Infrared (2MASS, VVV DR2):** the field is so crowded (~0.1 VVV stars per square arcsec)
  that faint matches mean nothing. Notable:
  - T3c: 2MASS 17460308-2905385 (Ks = 12.9) at 0.46". **Likely a radio star.**
  - T3a: 2MASS star Ks = 9.8 at 2.7".
  - T2b: only faint VVV stars (Ks >= 12.6), consistent with chance.
- **SIMBAD:** mirror overloaded; not checked.

### Updated ranking
1. **T2b**: compact, steep, variable at 5.5 GHz, no X-ray, no bright IR star. Best candidate.
2. **T2c**: compact, steep, hard absorbed X-ray source at 1.4" (two catalogs). Could be a
   young/energetic pulsar *or* an accreting binary; X-ray spectrum/timing would tell.
3. **T1**: steepest (alpha -2.5) but only 5.7 sigma; SIMBAD puts a candidate young stellar
   object 0.7" away (2026-12-01), so probably YSO-related. Demoted.
4. T3b: no counterparts, no spectral index.
5. T2a: crowded X-ray field, ambiguous.
6. Demoted: T3c (likely star), T3a (likely artifact next to a bright X-ray/IR source).

### VLASS 3 GHz forced photometry (2026-11-30, scripts/vlass_forced_photometry.py)
Quick Look images from CADC, tile T03t27, four epochs: VLASS1.1 (2018-02-15), 2.1 (2020-11-01),
3.1 (2023-06-15), 4.1 (2026-02-03). Results in results/vlass_photometry.csv and vlass_stamps.png.
- **No candidate detected in any epoch.** Local noise 0.5-2.5 mJy/beam, 4-18x the survey's
  typical 0.14 mJy: the positions sit in sidelobe stripes from Sgr A that Quick Look imaging
  doesn't clean.
- The measurements are artifact-limited: T1 is ~-2 sigma in all four epochs, so S/N ~2 positives
  (e.g. T2b 1.8 in 2020) are not meaningful either.
- Expected T2b flux at 3 GHz ~0.36 mJy vs 3-sigma limits of ~2.5-5.5 mJy, so the alpha limits
  (<= +1 to +3) are uninformative.
- Only result: no candidate flared above ~3-5 mJy at 3 GHz between 2018 and 2026.
- **Single Epoch images** (`--product se`) would be better cleaned, but as of 2026-11-30 CADC
  has none for this tile (only Quick Look in all four epochs). Rerun with `--product se` if they
  appear. Outputs then go to *_se files, leaving the Quick Look results untouched.

### T2b size at 5.5 GHz (Zhao+2020 GCCR060, table note 41)
Fitted size 0.50" +/- 0.20" x 0.20" +/- 0.15" (PA 134 +/- 30 deg) with a 0.6" x 0.25" beam,
detected at ~13 sigma in one epoch. Only ~2.5 sigma "resolved", and size fits near the detection
limit tend to come out too large, so this is weak. Scatter broadening for a GC source at 5.5 GHz
is only ~0.04", so if the size is real (~4000 AU at 8 kpc) T2b is not a bare pulsar (it could
still be a pulsar wind nebula). Deeper VLA data would settle it.

### Could the candidates be background galaxies? (2026-12-01, scripts/false_positive_estimate.py)
Method: 7,500 fake point sources injected into the real MeerKAT cutout and recovered with the
unchanged pipeline (effective search area vs flux); galaxy sky density from FIRST (946,432
sources over 10,575 deg^2 above ~1 mJy) and NVSS (~1.8 million over 33,884 deg^2, complete above
~3 mJy), N(>S) = 89.5 (S/mJy)^-0.51 per deg^2; galaxy spectral indices ~-0.78 with a ~5%
ultra-steep tail; measured-alpha errors from our own 111 detections.

| Case | Galaxies detected as compact | ...passing steep cut (tier 1+2) | ...tier 1 |
|---|---|---|---|
| Baseline | 1.8 | 0.28 | 0.09 |
| Pessimistic (alpha errors x2, 1.5x galaxy density, all compact) | 3.3 | 0.68 | 0.10 |
| **Observed** | | **4** | **1** |

- Background galaxies explain only ~0.3-0.7 of the 4 steep compact sources: roughly a 7-17%
  chance that any one of them, T2b included, is a background galaxy.
- So most of the steep compact sources are Galactic, or are steep-looking because of
  spectral-index systematics near bright diffuse emission (the 8" alpha map mixes in
  surrounding emission). "Galactic" does not mean pulsar: knots in nonthermal filaments and
  other compact Galactic synchrotron sources remain possible.
- T2b's steepness has independent support (MeerKAT in-band alpha -1.14 +/- 0.11, and ~-1.4
  between MeerKAT 1.28 GHz and VLA 5.5 GHz), so it is less likely to be a measurement artifact.

### Environment: on a filament or isolated? (2026-12-01, scripts/inspect_environment.py)
Method (revised the same day; the first version was biased toward "line-like" because it
took the strongest ridge pixel within ~3" and never removed the candidate itself):
1. Fit and subtract a beam-shaped point source at the candidate.
2. On the residual image, compute a Hessian ridge (filament) map at 3", 6" and 12" scales,
   in units of its own robust scatter, keeping only line-like structure.
3. Measure: a ridge through the position (within 4"), the distance to the nearest ridge
   >= 4 sigma, and whether a filament points at the position from a consistent direction
   across rings 8-50" but fades out before reaching it ("aligned").
4. Calibrate every number against random positions in the same image (300 for distances,
   400 for alignment), so each result comes with a chance rate.
Validated on synthetic fields (tests/test_filament.py): isolated point -> ISOLATED, point on
a filament -> ON, point just past a filament end -> NEXT TO, filament stopping ~15" short ->
ALIGNED (all pass). Close-ups: results/env_<label>.png.

| Candidate | Verdict | Detail |
|---|---|---|
| **T2b** | **ISOLATED** | No line-like structure above 1.5 sigma within 25" in any direction. Nearest real filaments ~30" (SSW) and ~40" (E), ~1-1.5 pc in projection. |
| T2c | aligned, **not significant** | A filament at PA ~125-134 deg (south-east) points at it, strongest 35-50" away (6.5 sigma) and fading below detection ~12-18" from T2c. But 32% of random spots in this image show the same pattern, so the alignment is not evidence of a physical link. |
| T1 | aligned, not significant | Filament from the west fading ~35" away; 35% chance rate. |
| T3b | ISOLATED | No ridge within 40". |

Takeaways:
- **T2b is genuinely isolated**: it is not a knot in a filament. That supports a discrete
  compact object.
- **T2c's "tail" is not established.** The Galactic Center is so full of filaments that a third of
  random positions have one pointing at them, and this filament gets brighter *away* from T2c,
  while pulsar-wind-nebula tails are usually brightest near the head. My earlier "T2c sits at
  the tip of a filament" was an over-reading of the picture.

Orientation note: the cutout has CDELT1 < 0, so image x increases to the **west**; in the
env_*.png panels negative x is east.

### T2c X-ray counterpart in detail (2026-12-01, CSC 2.1.1 via HEASARC, all columns)
2CXO J174523.0-290159, covered by 69 ACIS observations (1.93 Ms total).
- **Steady:** no variability flagged within or between observations (var_flag = F). Accreting
  binaries and cataclysmic variables usually flicker; pulsars/PWNe are steady. (Faint source,
  so a modest test.)
- **Very hard / heavily absorbed:** essentially no photons below ~2 keV (hardness HM = 0.999,
  HS = 0.94), so the column density is large (> ~5e22 cm^-2): at or beyond the GC, not a nearby
  foreground star.
- **Point-like** (extent_flag = F). Too faint (~100-200 counts) to resolve a small nebula, so
  this neither supports nor excludes a PWN.
- **Flux:** ~1.9e-15 erg/cm^2/s at 2-7 keV (absorbed). At 8 kpc, L_X ~ 1-4e31 erg/s.
- **Radio is far too bright for a star or CV:** S(1.28 GHz) / F_X gives L_X / L_nu(radio) ~ 1e11 Hz,
  whereas coronal stars follow the Guedel-Benz relation L_X / L_nu ~ 10^15.5 Hz. The ratio is
  distance-independent, so the radio source is ~10^4 times too radio-loud to be a star, and
  cataclysmic variables / quiescent X-ray binaries are similarly radio-faint. The radio
  emission is non-thermal from something else: consistent with a PWN (or a chance alignment
  of an unrelated X-ray source with a radio knot; ~10% chance within 2").
- **Geometry (downgraded):** the X-ray source is 1.9" from the MeerKAT radio peak at PA 338 deg,
  roughly opposite the south-east filament (PA ~125-134 deg). That would fit a bow-shock nebula,
  but the filament association itself is not significant (see Environment: 32% chance), the
  filament brightens away from T2c rather than toward it, and the offset is only ~2-3 sigma.
  So the geometry is no longer counted as evidence.
- Verdict: T2c is a **compact non-thermal radio source with a steady, hard, absorbed X-ray
  counterpart** that is far too radio-loud for a star or accreting binary. A pulsar or a compact
  pulsar wind nebula is one natural explanation, but the PWN "head-tail" picture is not
  supported. Tests that would settle it: high-resolution radio imaging (VLA A-config) for its
  size and shape, radio polarization, an X-ray spectrum, and a pulsation search.

### CDS catalogs via mirrors (2026-12-01; CDS Strasbourg still offline after a security incident)
**SIMBAD** (IDIA South Africa mirror, 10" radius):
| Cand. | Nearest SIMBAD objects | Verdict |
|---|---|---|
| **T2b** | nothing within 7.6"; at 7.6-9.5": two long-period variable stars and an X-ray source | **no counterpart** |
| T2c | CXOGC J174522.9-290158 at 3.0" (the Muno X-ray source already discussed), CXOU J174523.1-290205 at 4.5" | nothing new |
| **T1** | **SSTGC 573348, a candidate young stellar object (Spitzer GC survey, Yusef-Zadeh+2009) at 0.7"** | **demote**: likely a YSO-related source (matches the faint VVV star at 0.5") |
| T2a | X-ray sources at 3.1" and 3.4"; a maser in the 20 km/s molecular cloud at 5.4" | star-forming environment, caution |
| T3a | X-ray at 2.7"; dense cores and an H2O maser at 4.6-9" | star-forming region; already demoted |
| T3b | X-ray at 5.5" | no counterpart |
| T3c | variable star at 6.9" | not associated (but 2MASS star at 0.46", see above) |

**Nord+2004 330 MHz VLA survey** (J/AJ/128/1646; via HEASARC "gcps" and the IDIA VizieR mirror):
- Only 2 compact sources within 15' of Sgr A*, neither near our candidates. At 330 MHz the Sgr A
  complex swamps faint sources here; T2b's spectrum predicts ~4-6 mJy at 330 MHz, below the
  survey's ~8 mJy (5 sigma) limit even away from the centre, so non-detection is expected.
- None of their 30 pulsar candidates lies within our region; all are >= 20 mJy at 330 MHz and
  0.4-1.8 deg from Sgr A*. **T2b is not a previously listed candidate.**

### Quick look-ups (2026-12-01)
- **Gaia DR3:** nearest star is 3.1" from T2b's VLA position (GCCR060, ~0.05" accuracy):
  4057480107320070656, G = 19.1, parallax 0.94 +/- 0.31 mas (a foreground star ~1 kpc away).
  Not T2b's counterpart; ~20 Gaia stars lie within 30", so a 3" neighbour is common.
- **ASKAP circular polarization (RACS):** not constraining. At ~1.5 mJy at 888 MHz and RACS
  noise ~0.25 mJy, T2b would need > ~50% circular polarization to show up (pulsars typically
  ~8-10%). The Pritchard+2021 catalogue isn't on the available VizieR mirror anyway.

### Related surveys found (2026-12-03)
- **Effelsberg 4-8 GHz survey of the inner 10 pc (Desvignes et al. 2026, A&A 706, A113; arXiv:2507.08534):**
  37 pointings (centre on the magnetar plus rings of 6, 12, 18; 1.55' beam at 8 GHz), 1 h each, full Stokes,
  covering ~4.2' radius around Sgr A*. T2b (3.4' from the magnetar) lies inside the covered region, probably
  in the outer ring (exact beam not checked; positions only in their Fig. 1). Limits ~1.7-2.8 mJy kpc^2
  for P >~ 50 ms, i.e. ~25-41 uJy at 8.25 kpc, versus T2b's 130 uJy at 5.5 GHz (2019, variable). No new
  pulsar; "several weak" periodicity candidates (not listed) and a tentative single pulse at DM ~4550.
  They state the survey is not sensitive to millisecond pulsars. So a non-MSP T2b with most of its flux
  pulsed is now disfavoured at 1.9-4 GHz (this work) and at 4-8 GHz (theirs), unless intermittent or
  fainter in their epoch.
- **MeerKAT bulge image-based searches (Frail et al. 2024; Sengar et al. 2025):** select on circular
  polarization; known pulsars have median |V|/I ~8-10% while AGN cores and star-forming regions show
  <~0.5%. Their mosaics do not cover |b| < ~1 deg, so T2b was never examined this way.
- **MeerKAT GC raw data:** GC23 (capture block 1528480450, 2018-06-08, 10.8 h, full polarization, 3C286
  observed) has T2b 6.0' from the pointing centre. Restage from tape requested 2026-12-03.

### Deep X-ray limit at T2b (Chandra, Zhu, Li & Morris 2018; 2026-12-03)
The ultradeep catalogue (~4.5 Ms of Chandra data, inner 500" of the Galactic Center; T2b is 204"
from Sgr A*, inside the inner 250" where sensitivity is best) reaches an intrinsic 2-10 keV
luminosity of ~1e31 erg/s at 8 kpc.
- No 0.5-2 keV or 2-8 keV source within 6.9" of T2b's VLA position (GCCR060). The nearest 2-8 keV
  sources are 6.9", 7.5", 7.6" and 8.3" away (Seq 1448, 1515, 1474, 1377; 54-188 net counts),
  many times the Chandra position errors, so none is T2b.
- So L_X(2-10 keV) < ~1e31 erg/s, while T2b's radio luminosity is nu L_nu(5.5 GHz) ~ 5e28 erg/s
  (0.13 mJy at 8 kpc): L_R/L_X > ~5e-3.
- Accreting X-ray binaries and cataclysmic variables at this radio power would be X-ray sources
  hundreds of times above the limit (for hard-state X-ray binaries, nu L_nu at 5 GHz is typically
  ~1e-5 to 1e-4 of L_X). This makes an accreting binary very unlikely. The limit is consistent with
  a pulsar (millisecond pulsars are typically 1e30-1e32 erg/s) and with a background galaxy seen
  through the Galactic Center's heavy absorption, so it does not separate those two.

### Parkes search-mode data covering T2b (CSIRO Data Access Portal, ATNF Pulsar Observation Search)
Cone search 7' around T2b's VLA position, search-mode only: **1,030 public files** (plus a few
embargoed 2026 files). Best options:
| Pointing | Offset from T2b | Project / receiver | Date | Size | Notes |
|---|---|---|---|---|---|
| **Gm1260-0727** (17:45:36.22 -29:04:53.8) | **1.4'** | P991, UWL 0.7-4.0 GHz, Medusa | 2019-03-21 | 82 files x 12.3 GB = **~1.0 TB** | 80 min (4800 s); each file = 59 s of the full band; 53,248 x 0.0625 MHz channels, 64 us, 2-bit, 1 pol |
| GC_A00 (Sgr A*) | 3.4' | PX600 (looks like Breakthrough Listen at Parkes), UWL, Medusa | 2020-04-10..30 | 189 files, ~2.3 TB | 9 sessions; T2b's beam gain falls from ~0.85 at 1.4 GHz to ~0.3 at 4 GHz |
| Gm0420-0727, Gm0840-0000 | 3.7-4.3' | P991, UWL | 2019-03 | ~0.5-1 TB each | |
| GC, J1745-2900 (Sgr A* / magnetar) | 3.4' | P869, P626, P456..., 10/50cm, MARS 8.5 GHz, PDFB3/4 | 2013-2014 | small (GBs) | 512 channels |
Files are split in **time**, not frequency, so a partial download = shorter integration, not a
band subset. Processing needs PRESTO (or similar) under Linux/WSL.

Sensitivity sketch for Gm1260-0727 (80 min, ~3.3 GHz bandwidth, Tsys ~50 K): ~30-40 uJy for a
pulsar with a 5% duty cycle and no smearing. T2b is ~0.5 mJy at 2.4 GHz, so an **unscattered**
pulsar would be detected at high S/N.

**Implication:** the region has already been searched blindly (HTRU-S LowLat at 1.4 GHz, including
a 2024 FFA reprocessing within 1 deg of the GC; and presumably P991 / PX600 by their own teams).
A 1 mJy, unscattered, slowly spinning foreground pulsar at T2b would very likely have been found
already. So if T2b is a pulsar, it is more likely **scattered (i.e. at the GC), a binary
millisecond pulsar (acceleration), or intermittent**. A targeted search should therefore focus on the
upper half of the UWL band (less scattering), acceleration searches, and DMs up to ~3000.

### Parkes pipeline: test run and validation (2026-12-01, first 7-10 of 82 files)
Reduction (`scripts/parkes_stream_reduce.py`): 53,248 x 0.0625 MHz, 64 us, 2-bit -> 2048 x 1.625 MHz,
256 us, 8-bit. Layout check strongly prefers the standard PSRFITS byte order (0.88 vs 0.27);
~0.3% of samples clipped (interference spikes); files join with no gaps; ~3 min per 12 GB file.
Download speed 13-30 MB/s with 3 connections; one ~30 min stall (likely the PC sleeping).

PRESTO search (`scripts/presto_search.py`, WSL): upper band only (1953-4031 MHz, 1280 channels),
2400-2483 MHz blanked (Wi-Fi/microwave band produced a fake DM-1833 candidate), rfifind mask,
DM 0-3000, FFT search with red-noise removal, zmax 0, sift, prepfold.
- **Rehearsal on 6.9 min of data:** all strong candidates are terrestrial (exact 200 Hz and
  10000/1024 Hz clock signals, DM ~0 signals, one narrowband 2.45 GHz signal). Nothing real.
- **Magnetar SGR J1745-2900 (P ~3.766 s, DM 1778, ~4' off the pointing): not detected** in 6.9 min.
  The numpy fold gave S/N 18.1, but folds at wrong DMs/periods gave 13.6-24.6, so that is the
  noise floor of that statistic for 3-5 s periods. `fold_check.py` now calibrates against 40
  control folds by default.
- **Injection test** (`scripts/inject_pulsar.py`, six fake pulsars, ideal folded S/N 15 each, 6.9 min):

| Planted | First plan (downsampling set by bottom-of-band smearing) | Fixed plan (band-centre smearing) |
|---|---|---|
| 8.1 ms, DM 300 | found, sigma 9.7 | found, sigma 13.2 |
| 137 ms, DM 1700 | found, sigma 11.3 | found, sigma 11.7 |
| 23.8 ms, DM 1800 | found, sigma 6.8 | found, sigma 10.9 |
| 5.3 ms, DM 1750 | missed | **found, sigma 7.5** |
| 1.7 ms, DM 1780 | missed | missed (in-channel smearing ~0.9 ms at 3 GHz vs a 0.17 ms pulse) |
| 1.23 s, DM 2200 | missed | missed (slow periods suppressed by red-noise removal; needs an FFA search) |

  Recovered PRESTO sigma is ~50-90% of the ideal S/N, so a pulsar needs an ideal folded S/N of
  roughly 10-12 to clear the sigma-6 folding threshold. The fixed plan has 5,850 DM trials and took
  30 min for 6.9 min of data (estimate ~6 h for the full 80 min).
- **Known blind spots of this search:** MSPs with P < ~3 ms at DM ~1800 (channel width; would need
  re-reduction with narrower channels in the upper band) and periods > ~1 s (needs an FFA pass).

- **Real search on the first 10 files (9.8 min, fixed plan, 2026-12-01):** 533 sifted candidates,
  top 30 folded. Strongest are terrestrial again (exactly 200 Hz; 1906 Hz; a DM-0 signal at 40.76 ms).
  No convincing pulsar. Two weak candidates go on a **watch list** to re-fold in the full 80 min,
  where a real pulsar's S/N should grow about 2.8x (sqrt of 8x the time):
  - **4.14188 ms, DM ~1839** (search sigma 7.6; fold chi2 5.3, 5.2 sigma before trials; DM curve peaks
    cleanly; fitted p-dot -6e-10 would need ~45 m/s^2 of acceleration; no clear stripe in
    phase-vs-frequency). DM is in the Galactic Center range, so worth checking.
  - **1.67088 ms, DM ~745** (search sigma 7.1; fold chi2 7.7 with only 7 profile bins, 4.4 sigma;
    patchy in time and frequency). Probably noise.
  With ~5,850 DMs x ~10^6 frequencies searched, several sigma-7 noise candidates are expected.

- **Sensitivity at T2b** (`scripts/flux_limit.py`, plot `results/flux_limit_T2b.png`): radiometer
  equation channel by channel over 1953-4031 MHz (2.4 GHz band blanked, 15% assumed masked), T2b
  1.4' off the pointing, 80 min, 2 pols, G ~0.7 K/Jy, duty 5%, ideal S/N 11 (from the injection
  test), T2b-like spectrum (alpha -1.14). UWL Tsys is ~22 K over ~60% of the band (Hobbs et al.
  2020); the Sgr A complex in the beam adds an uncertain amount, so 30 K and 80 K are shown.
  Minimum detectable pulsed flux at 3 GHz, vs **T2b's expected ~360 uJy**:

| Period | Foreground (DM 500, no scattering) | GC, weak scattering (0.1 s at 1 GHz) | GC, magnetar-like (1.3 s at 1 GHz) |
|---|---|---|---|
| 2 ms | 67-180 uJy | 420-1100 uJy | washed out |
| 10 ms | 33-90 | 70-190 | washed out |
| 50 ms | 28-75 | 36-96 | 120-320 |
| 500 ms | 28-74 | 28-75 | 37-99 |

  So the full 80 min can rule out T2b as a pulsar (if most of its flux is pulsed) for nearly
  every case **except** fast MSPs behind Galactic Center scattering, P < ~50 ms with magnetar-like
  scattering, and binaries with strong acceleration (zmax 0 pass). Slow periods (> 0.5 s) rely
  on the FFA pass (`scripts/ffa_search.py`). Pulsars with low pulsed fractions or intermittent
  emission would also escape.

- **Full search, all 82 files (80.2 min, zmax 0, DM 0-3000, 2026-12-02):** 37,321 raw candidates ->
  775 after sifting; top 30 folded. **No convincing pulsar.**
  - Most of the strongest are terrestrial: exact clock-related periods (10.000, 1.3333, 35.000,
    8.3333, 32.000, 3.000, 400.0, 250.0, 56.000 ms; 17.778, 5.7143, 1.8182, 12.308, 11.034 ms =
    56.25, 175, 550, 81.25, 90.625 Hz), the 1906 Hz signal, and second-scale signals whose folds
    peak at DM 0 (3.736 s, 4.359 s, 3.113 s, 40.76 ms).
  - Weak, not obviously terrestrial, all about 4.3 sigma in the fold before trials (expected from
    noise given ~6,000 DMs x ~10^7 frequencies): **1.16679 ms, DM 597.9** (fold chi2 10.1, but only
    5 profile bins and no clear signal in phase-vs-frequency); **1.99264 ms, DM 918.4** (chi2 6.7,
    grows steadily with time; 501.85 Hz, close to but not exactly 500 Hz); 3.65581 ms DM 907;
    2.65560 ms DM 2948 (at the edge of the DM range). None stands out from the noise.
  - **Watch list re-folded over 80 min:** 4.1419 ms / DM 1839 fell from chi2 5.3 (9.8 min) to 3.7,
    and its best DM wandered to 1859; 1.6709 ms / DM 745 fell from 7.7 to 5.2. A real pulsar would
    have grown ~2.8x. **Both were noise.**
  - The only way to test the 4.3-sigma ones properly is an independent observation (e.g. PX600
    GC_A00 2020, or P991 Gm0420/Gm0840), folded at the same period and DM.

- **Binary-pulsar pass (zmax 100, DM 1000-2500, 80 min):** 391 sifted candidates, top 30 folded. The
  strongest are again exact clock periods (20.000, 35.000, 16.667, 7.500, 5.7143, 4.4444, 3.6364 ms)
  with zero fitted acceleration, plus the DM-0 second-scale signals. Best non-terrestrial-looking:
  **8.64094 ms, DM 1432** (fold 6.3 sigma, a = -3.8 m/s^2) and **6.29051 ms, DM 1649** (6.1 sigma,
  a = -3.8 m/s^2); several more at 5.2-6.0 sigma. Their accelerations are spread from -12 to +3 m/s^2,
  so two matching values among ~30 is not unusual. Given the search's size, ~6-sigma folds are
  consistent with noise; only an independent observation could confirm either.
- **FFA, first attempt (0.5-10 s):** not usable. A fixed S/N 7 cut was exceeded at every DM by
  wide-pulse trials driven by slow gain drifts; all 22 grouped candidates fold best at DM 0. Fixed:
  zero-DM filtering (`prepsubband -zerodm`, which subtracts the mean of all channels from each
  sample) and riptide's `find_peaks` dynamic threshold. Must be re-validated with the injected file.

- **FFA, fixed (zero-DM filter + riptide find_peaks), 2026-12-03:** validated on the injected file
  (planted 1.2345 s pulsar recovered at S/N 13.5, DM 2197.7; the 137 ms one at 4x its period).
  On the full 80 min: 14 candidates, 11 at round or clock-multiple periods (500, 525, 560, 580, 640,
  800, 960, 1500, 3000, 4500, 6000 ms). The other three were checked:
  - 505.71 ms (DM 2661) and 509.59 ms (DM 2862): re-fold chi2 2.3 and 2.6, best DM wandered by 450 and
    80 units -> noise.
  - 5009.6 ms (DM 2788): zero-DM-filtered fold at its own DM gave chi2 1.53, vs 2.05 at a control
    DM of 1500 -> noise (the plain fold is dominated by slow drift at this period and peaks at DM 0).

- **Single-pulse search (2026-12-03):** PRESTO `single_pulse_search.py` on all 5,850 DM trials,
  boxcars up to 50 ms. 4.66 million events above 6 sigma (far more than Gaussian noise would give,
  i.e. the data are dominated by interference), 6,539 groups above 7 sigma after grouping by time and
  DM. In the Galactic Center window (DM 1500-2100) the brightest pulse-like group is 9.5 sigma
  and none is credible:
  - The brightest ones occur at the same instant as groups at very different DMs (t = 2411.7-2412.3 s at
    DM 1159-1887; t = 375.83 s at DM 839, 1081, 1705, 1936; t = 1812.98 s at DM 1611 and 1747 plus a
    terrestrial group; t = 948.4 s and 3462.9 s each at two DMs). A real dispersed pulse peaks at
    one DM; a burst seen at many DMs at once is interference.
  - Most have widths at or near the largest boxcar (36-46 ms), typical of slow baseline changes.
  - Rough limit (radiometer equation, Tsys 30-80 K, G ~0.7 K/Jy, ~1.7 GHz usable, T2b 1.4' off axis):
    no 10-ms-wide pulse brighter than ~75-200 mJy peak at 2-4 GHz during the 80 min.
  Also note an artificial excess of events just above DM 1017, where the search starts averaging
  pairs of samples.

### Parkes Gm1260-0727 search: conclusion
No pulsar was found at T2b in 80 min of Parkes UWL data (1953-4031 MHz) with any of the four searches
(FFT zmax 0 over DM 0-3000; FFT zmax 100 over DM 1000-2500; FFA 0.5-10 s; re-folds of every weak
candidate). The pipeline was shown to work by recovering planted pulsars. Taken with the sensitivity
estimate above, if T2b's ~0.36 mJy (3 GHz) were mostly pulsed it would have been detected unless it is
(a) a fast pulsar (P < ~50 ms) behind strong Galactic Center scattering, (b) a binary with acceleration
beyond the zmax 100 range or with a short orbit, (c) intermittent or nulling during this 2019 epoch, or
(d) mostly unpulsed (low pulsed fraction / beamed away). Unexplored: P < ~3 ms at DM ~1800 (channel
width) and jerk searches. A single-pulse search (above) found no credible dispersed bursts either.

- **Split-half test of the two ~6-sigma binary candidates (2026-12-03):** each half of the 80 min
  folded separately (prepfold search around the candidate). 8.641 ms: first half 5.3 sigma at DM 1432,
  second half 4.2 sigma at DM **1479**. 6.291 ms: 5.3 sigma at DM 1648, then 4.2 sigma at DM **1630**.
  A real pulsar would keep its DM to within a few units (the full-data DM curves are ~5 units wide;
  a 17-47 unit error smears the pulse by 13-37 ms, more than the period). Both are noise.
- **No independent observation is as good as the one searched:** of 87 Parkes search-mode
  observations within 7' of T2b (`pulsar_data/parkes/obs_near_T2b.json`), all except the P991
  Gm1260-0727 set point 3.4' or more from T2b (best: PX600 GC_A00, 2020, 3 x 21 min per day), which
  roughly halves the sensitivity at 2-4 GHz. They could confirm a strong pulsar but not test a
  6-sigma one, so they were not downloaded.

### Breakthrough Listen GBT C-band search of T2b (2026-12-04)
Public BL Galactic Center survey data (Gajjar et al. 2021), high-time-resolution product
(`*.gpuspec.8.0001.fil`: 8-bit, 13312 x 0.366 MHz channels, 349.5 us, 3564-8439 MHz, 5 min per scan).
Searched 4174-8439 MHz (`--fmin 4200`, 11648 channels), DM 0-3000 in 1547 trials (step 1.94,
no downsampling), FFT zmax 0, 16 harmonics, top 30 folded.

| Scan | Start (UTC) | Offset from T2b | Relative gain at 6 GHz | Result |
|------|-------------|-----------------|------------------------|--------|
| C08_0043 | 2019-08-10 02:29:18 | 0.04' | ~1.00 | no pulsar (FFT + single pulse) |
| C08_0045 | 2019-08-10 02:39:37 | 0.47' | ~0.91 | no pulsar (FFT) |
| C07_0027 | 2019-08-07 05:17:09 | 0.53' | ~0.88 | no pulsar (FFT + single pulse) |

- **C08_0043:** 5 of 30 folds refold to DM 0 (47.15, 53.98, 75.80, 120.97, 208.17 ms, prepfold
  sigma 119-160; #1 at 75.77 ms appeared in 589 DM trials). The two next-strongest (53.30 and
  58.24 ms, ~22 sigma) drift to the low edge of the fold's DM range (463, 510), sit in two
  frequency blocks (4.3-4.8 and 7.5-8 GHz) with no dispersion sweep, and are patchy in time:
  periodic interference. All others are <= 11.6 sigma with best DM hundreds of units off.
- **C08_0045:** 12 of 30 folds go to DM 0 or drift to low DM (75.76 ms again, plus 1235, 21.07,
  31.10, 137.1 ms and others); the rest are <= 11 sigma with wandering DM. No period appears in
  both scans at a consistent DM (closest: 20.63 / 20.61 ms at DM 2617 / 2060, both ~2.5 sigma).
- **C07_0027 (32-bit `0001` product):** raw float power varies by large factors across the band
  and PRESTO sums channels unweighted, so a first run was dominated by a few bright channels
  (superseded, `results/bl_c07_0027/superseded_32bit_unscaled/`). `presto_search.py` now converts
  32-bit input to 8-bit while trimming, each channel scaled to 128 + 20 x (x - median) / sigma.
  Rerun: 9 of 30 folds go to DM 0 (76.11, 35.61, 175.05, 50.98 ms, ...) or drift hundreds of DM
  units low (12.06 ms 20 sigma -> DM 95; 40.11 ms 17 sigma -> DM 278; 19.34 ms 16 sigma -> DM 230);
  the rest are <= 5.2 sigma. No period matches either 2019-08-10 scan. Single pulses: 30 of 33
  groups broadband; 3 weak (7.0-7.2 sigma) at DM 2446-2978, none in DM 1500-2100.
  Injection on the scaled copy: 4.7 / 11.3 / 53.7 ms recovered at sigma 8.1 / 11.4 / 9.6 (same
  as C08_0043's 8.5 / 11.0 / 9.8); 2.1 ms, found at 6.7 sigma in C08_0043, fell just below the
  threshold here; 333 ms and 1.37 s missed again. The scaled 32-bit data yields fewer weak
  accelsearch candidates (1259 of 1547 trials had any) but the same sensitivity.
- **Single-pulse search (C08_0043, >= 7 sigma):** 15 groups: 9 broadband (every DM 0-3000),
  3 reaching DM ~0, 2 "candidates" at 0.37 s and 1.73 s (start-of-scan, maximum width 35 ms,
  DM 2480 / 2860 near the top of the range) and 1 at the edge of its DM range. None in the
  Galactic Center window DM 1500-2100.
- **Injection test (C08_0043, injected S/N 15 each):** recovered 2.1 ms (DM 1500, sigma 6.7),
  4.7 ms (DM 1800, 8.5, as 2nd harmonic), 11.3 ms (DM 1100, 11.0), 53.7 ms (DM 2000, 9.8);
  missed 333 ms and 1370 ms (red noise in a 5-min scan). Recovered sigma is about half the
  injected S/N, so the threshold corresponds to an injected S/N of about 12.
- **Sensitivity** (radiometer equation, injected S/N 12, G = 2 K/Jy, Tsys ~35 K including
  Galactic Center sky, 4.02 GHz usable, 300 s, 5% duty): unscattered P = 5 / 10 / 50 ms:
  ~42 / 35 / 31 uJy (C08_0043), ~46 / 38 / 34 uJy (C08_0045). With magnetar-like scattering
  (tau ~1.2 ms at 6.3 GHz): 5 ms ~79 uJy, 10 ms ~53 uJy; P ~2 ms is smeared out. Tsys and
  scattering are estimates; treat these as factor-~1.5 numbers.

- **Upper band only, 6.3-8.4 GHz (2026-12-05), for fast scattered MSPs** (magnetar-like scattering
  ~0.6 ms instead of ~1.2 ms; 403 DM trials, step 7.46): C08_0043 10 folds, C07_0027 8 folds.
  Every fold above 5 sigma goes to DM 0 (75.77, 69.46, 12.89, 4921 ms; 32.62, 42.61, 18.40 ms);
  the rest are <= 4.9 sigma.
- **Acceleration search zmax 200, DM 1000-2500 (2026-12-05), for tight binaries:** C08_0043 and
  C07_0027, 30 folds each. Strong folds are DM-0 interference (75.77, 4921, 1239, 48.43, 76.11,
  52.74 ms) or drift hundreds of DM units low (e.g. 51.92 ms 15.5 sigma -> DM 569; 74.36 ms
  17.4 sigma -> DM 425); the rest <= 5.5 sigma.
- **9.866 ms at DM ~1200 in C07_0027** (rank 1 of the scaled zmax-0 search, also found by zmax 200;
  prepfold 5.2 sigma with a DM peak that holds at 1201): the frequency-phase plot shows all of the
  signal in the bottom 2-3 subbands (~4.17-4.3 GHz, next to the 3.7-4.2 GHz satellite downlink
  band) and nothing above, so it is narrowband interference; it is absent from the 6.3-8.4 GHz run
  and from the other two scans. Future C-band runs could start at 4.3 GHz.

**C-band conclusion:** T2b's expected ~110 uJy at 6 GHz would have been seen if more than about
30-40% of it were pulsed, for periods 5-100 ms even with magnetar-like scattering. This closes
most of the "scattered millisecond pulsar" gap left by Parkes, on two separate days. What remains: P <~ 3 ms with strong
scattering, slow pulsars (P >~ 0.3 s, poorly covered by a 5-min FFT, but covered by the Parkes FFA),
binaries beyond zmax 200, intermittent emission on both days (2019-08-07 and 08-10), or a low pulsed fraction (very broad pulse; "beam pointing away" is excluded because T2b is seen in images).

### NRAO (VLA) archive coverage of T2b (2026-12-07, data.nrao.edu, 4' radius)
7,685 observations within 4' of T2b (1,661 VLA). Sensitivity = primary-beam gain at T2b
(FWHM ~42'/f[GHz]). Most useful A/B-configuration sets (all public):
| Project | Band | Config | Date | Offset | Gain | Note |
|---|---|---|---|---|---|---|
| 24B-326 | X (10 GHz) | A | 2024-12..2025-02, 8 EBs | 0.54' | 0.96 | "Exploring the Unique Radio Filaments and the GC"; pipeline-calibrated; ~675 GB |
| 15A-264 | X + Ku | A | 2015-08, 3 EBs | 0.43' | 0.94-0.97 | BUTS (Ku thermal survey); 4.6 TB (spectral line) |
| 16A-174 | C (6 GHz) | A, B | 2016 | 0.45' | 0.99 | GLOSTAR continuum survey; B calibrated |
| 15A-257 | C, X, K | A/B | 2015 | 0.55-0.67' | 0.7-0.98 | maser survey (line set-up) |
| 19A-397 | S (3 GHz) | A | 2019-08-25, 4 EBs | 3.16' | 0.87 | "Imaging Search for Binary and Millisecond Pulsars Near Sgr A*"; calibrated |
| 20B-004 / 22A-409 | L + S | A | 2021-02 / 2022-06 | 3.39' | 0.85-0.96 | "A search for pulsars around the GC in Rotation Measures"; calibrated; full polarization; 0.7-1.6 TB each |
| 19A-289 | C | A | 2019-09-08 | 3.80' | 0.44 | "Mining the Sgr A Complex..."; likely the Zhao+2020 2019 epoch |
| 14A-231, 14A-346 | L, C | A | 2014 | 3.4-3.8' | 0.44-0.96 | Sgr A complex; likely the 2014 epochs |
Many further C-band A/B epochs pointed at Sgr A* (1980-2026, gain ~0.5) could give a long light curve.
Size/scattering test: GC scatter broadening ~1.3"/f[GHz]^2 (0.6" at 1.5 GHz, 0.01" at 10 GHz), so
L/S A-config tests scattering size; X/Ku A-config (~0.2" beam) tests intrinsic structure.

**Image-based GC pulsar-search projects in the archive (details from the archive records, 2026-12-07):**
- **20B-004 (pilot, Feb 2021) and 22A-409 (May-Jun 2022), PI Kunal Mooley** (co-Is Sekhar, Jagannathan,
  Frail, Pen): "A search for pulsars around the Galactic Center in Rotation Measures". VLA A-config,
  L and S band, full polarization, pointed at Sgr A*; 4 + 8 sessions of ~310-430 GB, all pipeline-
  calibrated. The 22A-409 proposal abstract says the pilot detected the known GC pulsars and Sgr A*
  and found **two new steep-spectrum pulsar candidates** (positions not given). No refereed paper
  found; an undergraduate article (Hetrick, Mooley & Jagannathan 2020, Macalester J. Phys. Astron. 8,
  art. 7) describes an earlier RM search. Gain at T2b 0.96 (L) / 0.85 (S); at T2c 0.94 / 0.79.
- **19A-397 (Aug 2019), PI Robert Wharton** (co-Is incl. Torne, Kramer, Eatough, Lazio, Bower, Cordes,
  Desvignes, Chatterjee): "Imaging Search for Binary and Millisecond Pulsars Near Sgr A*": deep
  **Stokes V (circular polarization)** imaging at 3 GHz, A-config, sensitive 1-450" from Sgr A*
  (T2b 204", T2c 242" are inside). 4 sessions of 68-80 GB, pipeline-calibrated. Gain at T2b 0.87,
  at T2c 0.82. No paper found. This is the smallest direct circular-polarization test of T2b and T2c.

**Coverage of T2c (VLA, 4' radius, 5,440 observations):** best high-resolution sets: 15A-264 (X/Ku,
A, 2015, 0.63', gain 0.94/0.87), 14A-247 (X/Ka, A, 2014, 0.41'), 16A-174 (GLOSTAR C, A/B, 2016,
1.36', gain 0.90), VLASS 4.1 (S, 2026, 0.63'), 19A-397 / 20B-004 / 22A-409 (above). 24B-326 (X) is
2.36' from T2c (gain 0.42).

**19A-397 session 2019-08-25, first imaging (v1, 2026-12-08; results/vla/19A-397_0825_v1_*):** calibrated
MS (NRAO restore, 146 GB tar streamed with scripts/stream_untar.py). The session is a 4-pointing pattern
(SgrA N/S/E/W, ~40 min each, S band 2.05-3.95 GHz, beam 1.49" x 0.51"); v1 used field "SgrA S" only
(3.16' from T2b, 3.8' from T2c), hogbom, 20,000 iterations, no self-calibration.
- **Check passed:** Sgr A* I = 708 mJy, V = -1.93 mJy, **V/I = -0.27 +/- 0.01 %**, matching the known
  -0.3 % (Bower et al.), so the circular-polarization calibration is sound.
- **T2b, T2c not detected in Stokes I**: the clean stopped at its iteration limit with 4.8 mJy peak
  residuals; the 20" cutouts are dominated by stripes from undeconvolved Galactic Center emission
  (I rms 259 uJy at T2b, 129 uJy at T2c). Stokes V rms 25 uJy (T2b) and 16 uJy (T2c), ~3x thermal;
  no V signal (T2b V = 19 +/- 25 uJy, T2c V = -9 +/- 16 uJy).
- **v2 (2026-12-09):** 2 rounds of phase self-cal on Sgr A* (120 s, 30 s; gaintype T), mtmfs nterms 2,
  scales 0/6/20 px, 300,000 iterations (hit the limit; I peak residual 4.8 -> 0.34 mJy). Sgr A*
  V/I = -0.31 +/- 0.01 % (check passes again). Barely better at the targets: T2b I rms 190 uJy, V rms
  24 uJy; T2c I rms 111 uJy, V rms 17 uJy; neither detected in I or V. The T2b cutout shows regular
  parallel stripes (~3" period, fixed position angle) in I and V: the signature of a few bad
  visibilities (RFI or a bad baseline), not of deconvolution errors. Next (v3): flag residual
  outliers (rflag/tfcrop on corrected - model) and re-image.
- **v3 (2026-12-09):** rflag + tfcrop on the residuals flagged a further 6.9 % (10.7 -> 17.6 %), then the
  same imaging. No change at the targets: T2b I rms 186 uJy, V = -42 +/- 23 uJy; T2c I rms 103 uJy,
  V = 28 +/- 18 uJy; Sgr A* V/I = -0.30 %. So the stripes are not from a few bad visibilities either;
  diagnosing with full-field residual maps (scripts/vla_diag.py).
- **Diagnosis (v3 residual maps, results/vla/19A-397_0825_v3_diag.png):** the residuals form radial spokes
  centred on Sgr A* (0.66 Jy), falling slowly with distance (residual I rms 197 uJy within 0.5' of Sgr A*,
  149 uJy at 2-2.5', 120 uJy at 3-3.5'; V 21 -> 15 uJy); the stripes at T2b point at Sgr A*. Dynamic
  range ~4,000. Spokes like these come from errors on the bright source that phase-only self-cal cannot
  fix (antenna amplitude errors and/or Sgr A*'s intrinsic variability). East of Sgr A* (around T2c)
  there is also a blotchy ~10" pattern from extended emission larger than the largest clean scale.
  Next (v4): amplitude+phase self-cal (gaintype T, 300 s) and a 60-px (9") clean scale.
- **v4 (2026-12-10):** amplitude+phase self-cal (300 s, gaintype T) on top of the phase rounds, scales
  0/6/20/60 px. No improvement: residual I rms 184 uJy near Sgr A* -> 112 uJy at 3-3.5'; T2b I rms
  204 uJy, V = -32 +/- 25 uJy; T2c I rms 103 uJy, V = -32 +/- 18 uJy; Sgr A* V/I = -0.32 %.
  The field pointings (SgrA N/S/E/W) are only 15" from Sgr A*, so bandwidth/time smearing of Sgr A*
  is not the cause. Most likely: each pointing has only 8 five-minute snapshots spread over 3.5 h,
  so the point-spread function has strong radial spoke sidelobes, and any inconsistency in the model
  of Sgr A* and the mini-spiral between snapshots (Sgr A* varies on minute-hour timescales) leaves
  spokes at ~1/4,000 of 0.66 Jy. Fixing that needs per-scan modelling of Sgr A* (peeling) or many
  more snapshots (all 4 pointings x 4 sessions).
- **Status of the 19A-397 test:** after four imaging passes (~25 h of computing) the one-session data
  cannot reach the ~5-10 uJy Stokes V noise needed; neither T2b nor T2c is detected in Stokes I
  (rms 100-200 uJy), so no V/I can be formed. Stokes V at the positions: T2b -32 +/- 25 uJy,
  T2c -32 +/- 18 uJy (no signal; |V| < ~75 and ~55 uJy at 3 sigma).
- **Peeling Sgr A* (2026-12-10, scripts/vla_peel_sgra.py):** subtracted the rest-of-field model, solved
  60-s amplitude+phase gains per polarization toward Sgr A*, subtracted it and re-imaged 90" fields.
  The visibilities confirm it worked (median |vis| 0.77 Jy -> 0.14 Jy; Sgr A* model 0.74 Jy), but the
  noise at the targets did not change (T2b I rms 237 uJy, V = -26 +/- 22 uJy; T2c I rms 105 uJy,
  V = -31 +/- 17 uJy). So Sgr A* itself is not what limits the images: the residual spokes come from
  the extended Sgr A West/East emission (also centred on Sgr A*), which an 8-snapshot uv coverage
  cannot deconvolve to the ~1e-5 level needed. **Conclusion: this VLA session cannot test T2b/T2c.**
  The MeerKAT GC23 track (10.8 h continuous, 64 dishes, full polarization) is the right data set.

### T2c: literature and archive check (2026-12-05)
T2c = 17:45:23.02 -29:02:00.9 = G359.890-0.007, 4.0' from Sgr A*.
- **Not a named object.** No paper or catalogue found that names or discusses it. Nearby named
  features are unrelated: Sgr A-F (G359.90-0.06) 3.3' away, Sgr A-E X-ray wisp (G359.89-0.08)
  4.4' away, B2 Ia supergiant S174523.1 (Mauerhan+2007) 88" away. Not among the 57 compact radio
  sources associated with filaments in the MeerKAT mosaic (Yusef-Zadeh+2022, nearest 6.5' away),
  not in Zhao+2020 (variables/transients), not an ATNF pulsar, not a Nord+2004 or Hyman+2019
  candidate. The MeerKAT bulge circular-polarization searches (Frail+2024) do not reach |b| < ~1 deg.
- **X-ray, Zhu, Li & Morris 2018 ultradeep catalogue (~4.5 Ms):** Seq 410 at 266.34598 -29.03317,
  1.5" from T2c (position error 0.13"): 303 (+24/-32) net counts at 2-8 keV, **not detected at
  0.5-2 keV** (absorbed, consistent with GC distance). A second source (Seq 416/417, 214 net counts)
  is 4.3" away (= CXOU J174523.1-290205), separate. The 1.5" radio-X-ray offset is ~1.5-2x the
  combined errors (MeerKAT position ~1" for a 4" beam at this S/N), so the match is plausible but not
  exact; a VLA position would settle it.
- **Pulsation data:** Parkes P991 pointing Gm0840-0000 (2019-03-13, 31 x ~1 min, UWL) is 1.6' from
  T2c (gain ~0.84 at 3 GHz); download/reduction started 2026-12-05. The searched T2b data
  (Gm1260-0727) contained T2c at 4.1' (gain ~0.15-0.34), a weak constraint only. GBT BL C-band scans
  near T2b have gain < 2% at T2c.
- **Gm0840-0000 search (2026-12-06):** 31 files, 30.3 min, 2048 ch x 256 us (no gaps, 0.3-0.5%
  clipped), searched like the T2b data: FFT zmax 0 (DM 0-3000), zmax 100 (DM 1000-2500), FFA
  0.5-10 s, single pulses. **No pulsar at T2c.**
  - The strongest candidates are interference: most refold to DM ~0; many have round periods
    (5.000, 7.500, 8.333, 20.000, 64.000, 160.000, 500.002, 999.9, 1999.6 ms); 728.756 ms (prepfold
    97 sigma at "DM 1475") is a pure sinusoid (1 harmonic) found in 5850 DM trials, broadband with no
    dispersion sweep, an instrumental or RFI power modulation; 609.84 ms wanders from DM 42 to 715.
  - Remaining folds at GC DMs are <= 6.3 sigma (3.262 ms DM 1540; 11.068 ms DM 1437; 12.301 ms DM
    2332), the level the earlier split-half tests showed to be noise. None matches a candidate in the
    Gm1260-0727 data (which also covered T2c) at a consistent period and DM.
  - Single pulses: 2 weak groups (7.4 sigma) in DM 1500-2100 among 876,569 events >= 6 sigma; the
    333.2 s event appears at DM 2088, 2207 and 2532 at once (broadband interference).
  - Limits at T2c (radiometer scaling of the T2b limits by beam gain and sqrt(time); P >~ 10 ms,
    unscattered to weak scattering): Gm0840 ~51-153 uJy, Gm1260 ~78-235 uJy at 3 GHz, versus
    T2c's expected ~430 uJy (1.05 mJy at 1.28 GHz, alpha -1.06). So T2c was not a pulsar with more
    than roughly a third of its flux pulsed on 2019-03-13 or 2019-03-21, unless it is a fast MSP
    behind strong scattering (2-4 GHz smearing is tens of ms for magnetar-like scattering), a
    binary beyond zmax 100, or intermittent.
- **GBT C-band, BL scan C06_0044 (2019-08-10 02:34:28 UTC, 0.61' from T2c; gain 0.88 / 0.77 / 0.66
  at 4.5 / 6.3 / 8.0 GHz; searched 2026-12-06)**, `.gpuspec.8.0001` product, same pipeline as the T2b
  C-band scans but starting at 4.3 GHz: FFT zmax 0 (DM 0-3000), zmax 200 (DM 1000-2500), 6.3-8.4 GHz
  only, single pulses. **No pulsar.** Every fold above ~10 sigma refolds to DM 0 (75.77, 48.91,
  226.1, 1037, 56.20, 145.2, 69.46 ms, ...) or drifts hundreds of DM units low (e.g. 41.55 ms 14.5
  sigma -> DM 489); the rest are <= 9.6 sigma with drifting DM, or <= 5 sigma. Single pulses: 10
  groups >= 7 sigma, all broadband interference; none pulse-like.
  Limits at T2c (C08_0043 injection-calibrated limits / gain 0.77; T2c expected ~190 uJy at 6.3 GHz):
  P = 5 / 10 / 50 ms: ~54 / 45 / 41 uJy unscattered (pulsed fraction < ~28 / 23 / 21%), ~102 / 69 /
  43 uJy with magnetar-like scattering (< ~53 / 36 / 22%).

### Bottom line of the cross-match
None of the 7 MeerKAT candidates is a known pulsar or a previously published pulsar candidate.
T2b is the strongest: compact, steep, variable at 5.5 GHz (Zhao+2020 GCCR060), no X-ray source,
and inside the BL 8' bulge.

## Next steps
1. Cross-match the 7 positions with ATNF pulsars, Chandra GC point sources and earlier VLA
   compact-source lists.
2. Check archival VLA data for circular polarization or variability at these positions.
3. Two tier-2 candidates fall inside the BL 8' bulge. If the authors share data, the BL short
   pointings whose 1.4' beams cover them could be re-searched with a lower threshold, since a
   targeted position needs far fewer trials than a blind search.

## T2c: stacked Chandra spectrum, Fe-line test and variability (2026-12-12)

**Counterpart.** The Chandra Source Catalog (2.2) source nearest T2c is 2CXO J174523.0-290159, 1.7″ from the MeerKAT position. Its X-ray position error is 0.32″ (95 %). It is flagged as confused: two other sources lie 4.5″ (2CXO J174523.1-290204) and 7.8″ away. With three sources in 8″, I estimate (not computed) a 10–15 % chance that the 1.7″ match is a coincidence. Catalogue hardness ratio H–M = 1.00, meaning no photons below 2 keV.

**Data.**
- 125 ACIS observations are listed in the catalogue stacks. 61 put the source on an active, non-grating chip (`results/chandra_t2c/obsids.csv`); 58 extracted cleanly. 1561 had only a merged event file; 6646 and 7559 failed in the specextract weight-map step.
- Total 1.74 Ms, at 3.7–8.7′ off-axis.
- 2″ source circle and 4–15″ background annulus, with the catalogue sources masked (`scripts/chandra_t2c_extract.py`).
- Fits are 2–8 keV, unbinned, using the W-statistic with tbabs (wilm/vern) and 90 % intervals (`scripts/chandra_t2c_fit.py`).

| | T2c counterpart (J174523.0-290159) | Neighbour, pipeline check (J174523.1-290204) |
|---|---|---|
| Net counts 2–8 keV | 99.0 (161 in aperture) | 176.5 (243 in aperture) |
| Power law: N_H (10²² cm⁻²) | 15.3 (4.5–37.7) | 14.9 (1.8–25.7) |
| Power law: Γ | 1.37 (−0.20 to 4.24) | 0.16 (−1.48 to 1.23) |
| apec: kT (keV), Z/Z☉, N_H | 3.9 (>1.2), 0.93, 20.7 (12.4–41.9) | 6.9 (3.9–10.0), 5 (≥2.0, at model limit), 23.4 (18.3–31.1) |
| 6.7 keV line EW (keV) | 0.49, 90 % upper 1.88; Δwstat vs power law = 1.49 (not significant) | 1.35 (≈0.75–3.14); Δwstat = 21.99 |
| Flux 2–8 keV, unabsorbed (power law) | 6.7×10⁻¹⁵ erg s⁻¹ cm⁻² | 1.2×10⁻¹⁴ |
| Constant-rate test (58 obs) | p = 0.41 | p = 4.5×10⁻⁵ |

Catalogue comparison for the neighbour: CSC power law N_H = 7.5×10²² (68 % upper 28×10²²), Γ = −1.0 (−2.9 to 1.9). This agrees with our fit within its errors, so the pipeline passes.

**Fe-line sensitivity (300 simulations per row; detection means Δwstat > 2.71).**

| True EW | T2c: fraction detected | Neighbour: fraction detected |
|---|---|---|
| 0 (false alarms) | 0.06 | 0.05 |
| 0.15 keV | 0.10 | 0.19 |
| 0.30 keV | 0.14 | 0.50 |
| 0.50 keV | 0.14 | 0.80 |
| 1.00 keV | 0.34 | 0.99 |

**Conclusions.**
1. **T2c's X-ray counterpart lies at the Galactic Centre or beyond.** N_H ≥ 4.5×10²² cm⁻² (power law, 90 % lower bound), comparable to the column towards Sgr A*. This rules out a foreground star or nearby accreting white dwarf as the X-ray source. At 8.2 kpc, L(2–8 keV) is roughly 5–7×10³¹ erg s⁻¹ for the power-law and apec fits. That is consistent with a pulsar or pulsar wind nebula, and equally with a Galactic Centre accreting white dwarf.
2. **The Fe-line test cannot decide.** With 99 net counts, even a 1 keV equivalent-width line is detected only 34 % of the time. The non-detection therefore says nothing about a white-dwarf origin. The same method clearly detects the line in the brighter neighbour.
3. **No variability is detected** (p = 0.41). With these counts this is a weak constraint either way.
4. **The neighbour 4.5″ away has the signature of a Galactic Centre accreting white dwarf:** a hot (kT ≈ 7 keV), iron-rich plasma with a strong 6.7 keV line, Galactic Centre absorption, and significant variability. T2c's radio position is 1.7″ from the counterpart and 4.5″ from this neighbour, so the radio source is not the neighbour. The neighbour still shows what most faint X-ray sources here are.
5. **Net:** the Chandra archive cannot settle what T2c is beyond placing its X-ray match at Galactic Centre distance. The discriminating tests remain radio polarization and variability (MeerKAT GC23) and deeper pulsation searches.

**Limits.**
- Archive event files were not reprocessed.
- The constant-rate test ignores differences in effective area between pointings (θ 3.7–8.7′).
- No slow-pulsation search was done: no single observation has more than 17 counts in the aperture, about 11 of them expected background.
- The light-curve error bars are Gehrels 1σ limits on aperture counts.

Files: `results/chandra_t2c/` (`fits_*.csv`, `fe_sims_*.csv`, `variability_*.json`, `*_spectrum.png`, `lightcurve_*.png`, `extract_summary_*.csv`). Data are in `C:\Users\alisa\chandra` (1.2 GB), not in the repo.

## T3b: Parkes archive coverage (2026-12-12, `scripts/parkes_find_obs.py --target T3b --radius 10`)
- 231 search-mode observations lie within 10' of T3b (`pulsar_data/parkes/obs_near_T3b.json`).
- The Gm0840-0000 data already searched for T2c are 5.8' from T3b. The gain there is 0.38/0.11/0.02 at 2/3/4 GHz, about 7.6x worse than for T2c at 3 GHz, so that search does not constrain T3b. Expected T3b flux at 3 GHz is about 0.15-0.28 mJy for alpha -1.4 to -0.7.
- The best unused pointing is **Gm0420+0727** (P991, 2019-04-21, UWL). It is 2.0' from T3b and lasts about 88 min (90 files of 58.7 s, 1.11 TB raw), with gain 0.89/0.77/0.63 at 2/3/4 GHz. Estimated limits are about 30-100 uJy at 3 GHz, scaled from the Gm0840 limits for T2c and not yet injection-tested.
- Other options:
  - GC_0.02+0.09 (PX600, 2020-04-25): 2.4', 3 x ~10.5 min.
  - G0420+0727: 3.2', ~88 min.
  - P860 G000.0+00.0 (2018): 2.0', nine ~75 min sessions at 1.4 GHz, 0.02 TB each. These are only sensitive to slow or weakly scattered pulsars.
- Not yet downloaded.
