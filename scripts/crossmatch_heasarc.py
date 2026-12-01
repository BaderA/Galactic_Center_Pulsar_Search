"""Cross-match results/candidates.csv against known pulsars and X-ray catalogs (NASA HEASARC).

Run from the project root on a machine with internet access (your PyCharm environment):
    python scripts/crossmatch_heasarc.py               # tiers 1-3 only
    python scripts/crossmatch_heasarc.py --radius 6    # search radius in arcsec

Catalogs: atnfpulsar (ATNF pulsar catalog), csc (Chandra Source Catalog), xmmssc (4XMM).
Writes results/crossmatch.csv with every catalog source inside the radius.

Chance-coincidence warning: near Sgr A* the Chandra catalog has ~3,500 sources within 6',
about 0.0085 per square arcsec, so a random position has ~10% chance of a CSC source
within 2" and ~24% within 3". Treat matches beyond ~2" as weak.
"""
from __future__ import annotations

import argparse
import csv
import math
import os
import urllib.parse
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLES = ("atnfpulsar", "csc", "xmmssc")
URL = "https://heasarc.gsfc.nasa.gov/xamin/query?table={t}&position={p}&radius={r}&format=text"


def sexa_to_deg(ra: str, dec: str):
    h, m, s = (float(x) for x in ra.split())
    sg = -1 if dec.strip().startswith("-") else 1
    d, dm, ds = (abs(float(x)) for x in dec.split())
    return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)


def query(table: str, ra: float, dec: float, radius_arcsec: float):
    url = URL.format(t=table, p=urllib.parse.quote(f"{ra:.6f},{dec:.6f}"), r=radius_arcsec / 60)
    text = urllib.request.urlopen(url, timeout=60).read().decode()
    body = text.split("---- Messages")[0].strip().splitlines()
    if len(body) < 2 or "|" not in body[0]:
        return []
    cols = [c.strip() for c in body[0].split("|")]
    rows = []
    for line in body[1:]:
        if "|" not in line:
            continue
        rows.append(dict(zip(cols, (v.strip() for v in line.split("|")))))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", default=os.path.join(ROOT, "results", "candidates.csv"))
    ap.add_argument("--radius", type=float, default=6.0, help="arcsec")
    ap.add_argument("--all", action="store_true", help="include rejected sources too")
    args = ap.parse_args()

    cands = [r for r in csv.DictReader(open(args.candidates))
             if args.all or r["tier"] in ("1", "2", "3")]
    out = []
    for c in cands:
        ra, dec = float(c["ra"]), float(c["dec"])
        for t in TABLES:
            for m in query(t, ra, dec, args.radius):
                try:
                    mra, mdec = sexa_to_deg(m["ra"], m["dec"])
                except (KeyError, ValueError):
                    continue
                sep = math.hypot((mra - ra) * math.cos(math.radians(dec)), mdec - dec) * 3600
                out.append({"tier": c["tier"], "cand_ra": f"{ra:.5f}", "cand_dec": f"{dec:.5f}",
                            "catalog": t, "name": m.get("name", m.get("srcid", "")),
                            "sep_arcsec": f"{sep:.2f}", **{k: v for k, v in m.items() if k not in ("ra", "dec")}})
        print(f"tier {c['tier']} ({ra:.4f}, {dec:.4f}): "
              + (", ".join(f"{o['catalog']} {o['name']} @ {o['sep_arcsec']}\"" for o in out
                           if o['cand_ra'] == f'{ra:.5f}') or "no matches"))
    path = os.path.join(ROOT, "results", "crossmatch.csv")
    keys = sorted({k for o in out for k in o}, key=lambda k: (k not in ("tier", "cand_ra", "cand_dec", "catalog", "name", "sep_arcsec"), k))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(out)
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
