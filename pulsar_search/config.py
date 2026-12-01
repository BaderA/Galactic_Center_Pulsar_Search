"""All tunable numbers in one place."""

# Reference positions (J2000)
SGR_A_STAR = ("17:45:40.0409", "-29:00:28.118")      # also the BL "A00" deep pointing center
KNOWN_SOURCES = {
    "Sgr A*": SGR_A_STAR,
    # ~2.4" from Sgr A*: blended with it at MeerKAT's 4" resolution
    "SGR J1745-2900 (magnetar)": ("17:45:40.164", "-29:00:29.82"),
}
MATCH_RADIUS_ARCSEC = 4.0

# Perez et al. 2026 (arXiv:2602.08922) survey footprint
BL_BEAM_RADIUS_ARCSEC = 42.0     # 1.4' HPBW at 10 GHz -> 0.7' radius
BL_BULGE_RADIUS_ARCSEC = 240.0   # ~8' diameter bulge region

# Region processed around Sgr A* (half-width of the square cutout)
CUTOUT_HALF_WIDTH_ARCMIN = 6.0

# Source finding
SNR_THRESHOLD = 5.0

# Candidate selection
MAX_COMPACTNESS = 1.5            # integrated / peak (Frail et al. 2024)
STEEP_ALPHA = -1.0               # S ~ nu^alpha; known pulsars average about -1.6
