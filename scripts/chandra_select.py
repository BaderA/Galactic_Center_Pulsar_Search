"""Decide which Chandra obsids cover T2c's X-ray counterpart on an active, non-grating ACIS chip.
Usage (ciao env): python chandra_select.py DATA_DIR OUT_CSV"""
import csv, glob, math, os, sys
from pycrates import read_file
from ciao_contrib.runtool import dmcoords
SRC = (266.3457766, -29.0331224)          # 2CXO J174523.0-290159 (CSC 2.1 position)
data, out = sys.argv[1], sys.argv[2]
rows = []
for d in sorted(glob.glob(os.path.join(data, "[0-9]*")), key=lambda p: int(os.path.basename(p))):
    evts = glob.glob(os.path.join(d, "primary", "*evt2*"))
    if not evts:
        continue
    evt = evts[0]
    cr = read_file(evt + "[#row=0:1]")
    h = {k: cr.get_key_value(k) for k in ("OBS_ID", "GRATING", "RA_PNT", "DEC_PNT", "TSTART", "LIVETIME", "DETNAM", "DATAMODE")}
    # sky pixel and off-axis angle of the source (pointing-based; asol not needed for sky coords)
    dmcoords.punlearn()
    dmcoords(evt, asolfile="none", option="cel", celfmt="deg", ra=SRC[0], dec=SRC[1])
    x, y, theta = float(dmcoords.x), float(dmcoords.y), float(dmcoords.theta)
    box = read_file(f"{evt}[x={x-25}:{x+25},y={y-25}:{y+25}][cols ccd_id]")
    n = box.get_nrows()
    ccd = -1
    if n:
        import numpy as np
        vals = box.get_column("ccd_id").values
        ccd = int(np.bincount(vals).argmax())
    keep = int(n >= 3 and str(h["GRATING"]).upper() == "NONE" and theta < 10)
    rows.append([h["OBS_ID"], h["GRATING"], h["DETNAM"], h["DATAMODE"], f"{h['TSTART']:.1f}",
                 f"{h['LIVETIME']:.1f}", f"{theta:.2f}", ccd, n, keep])
    print(*rows[-1])
with open(out, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["obsid", "grating", "detnam", "datamode", "tstart", "livetime_s", "theta_arcmin",
                "ccd_at_src", "events_in_25px_box", "keep"])
    w.writerows(rows)
print("kept", sum(r[-1] for r in rows), "of", len(rows), "->", out)
