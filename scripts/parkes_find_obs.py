"""List every public Parkes search-mode observation within a few arcminutes of a candidate (default T2b).

Groups the CSIRO Data Access Portal files by observation (file-name prefix + backend) and prints
one line per observation: project, source name, date, offset from T2b, number of files, size.
Saves everything (minus download links) to pulsar_data/parkes/obs_near_T2b.json.

    python scripts/parkes_find_obs.py              # Windows Python, needs internet
    python scripts/parkes_find_obs.py --radius 5
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import parkes_stream_reduce as psr  # noqa: E402

TARGETS = {"T2b": ("17:45:34.19", "-29:03:36.8"), "T2c": ("17:45:23.02", "-29:02:00.9"),
           "T3b": ("17:45:21.05", "-28:54:44.2")}


def sexa_deg(s: str, hours: bool) -> float:
    sign = -1 if s.strip().startswith("-") else 1
    p = [abs(float(x)) for x in s.replace("+", "").replace("-", "").split(":")]
    v = p[0] + p[1] / 60 + (p[2] if len(p) > 2 else 0) / 3600
    return sign * v * (15 if hours else 1)


def first(row: dict, *keys):
    for k in keys:
        if k in row and row[k] not in (None, ""):
            return row[k]
    return None


def coord(v, hours: bool):
    if v is None:
        return None
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(v)
    except ValueError:
        return sexa_deg(str(v), hours)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--radius", type=float, default=7.0, help="arcmin")
    ap.add_argument("--target", default="T2b", choices=sorted(TARGETS))
    ap.add_argument("--out", default=None, help="default pulsar_data/parkes/obs_near_<target>.json")
    a = ap.parse_args()
    T2B = TARGETS[a.target]
    a.out = a.out or os.path.join(psr.ROOT, "pulsar_data", "parkes", f"obs_near_{a.target}.json")
    q = dict(observationMode="Search", coneRaHms=T2B[0], coneDecDms=T2B[1], coneRadius=str(a.radius),
             rpp="100", so="ASC")
    rows, page = [], 1
    while page < 60:
        j = psr.http_json(psr.SEARCH_API + "?" + urllib.parse.urlencode({**q, "p": str(page)}))
        got = j.get("files", [])
        rows += got
        print(f"page {page}: {len(got)} files", flush=True)
        if len(got) < 100:
            break
        page += 1
    if not rows:
        print("no files found")
        return 1
    print("fields available:", ", ".join(sorted(rows[0].keys())))
    t_ra, t_dec = sexa_deg(T2B[0], True), sexa_deg(T2B[1], False)
    groups: dict[tuple, dict] = {}
    for r in rows:
        r = {k: v for k, v in r.items() if k != "presignedLink"}
        fn = r.get("filename", "?")
        prefix = fn.rsplit("_", 1)[0] + "_" if "_" in fn else fn
        key = (prefix, r.get("backend"))
        g = groups.setdefault(key, {"prefix": prefix, "backend": r.get("backend"), "files": 0, "bytes": 0,
                                    "example": r})
        g["files"] += 1
        g["bytes"] += int(r.get("fileSize", 0) or 0)
    out = []
    for g in groups.values():
        e = g["example"]
        ra = coord(first(e, "raj", "ra", "RA", "raHms", "rightAscension", "coneRa"), True)
        dec = coord(first(e, "decj", "dec", "DEC", "decDms", "declination"), False)
        off = None
        if ra is not None and dec is not None:
            d = math.degrees(math.acos(min(1.0, math.sin(math.radians(dec)) * math.sin(math.radians(t_dec)) +
                                            math.cos(math.radians(dec)) * math.cos(math.radians(t_dec)) *
                                            math.cos(math.radians(ra - t_ra)))))
            off = d * 60
        out.append({"prefix": g["prefix"], "backend": g["backend"], "files": g["files"],
                    "TB": g["bytes"] / 1e12, "offset_arcmin": off,
                    "source": first(e, "source", "sourceName", "target"),
                    "project": first(e, "project", "projectId", "projectCode"),
                    "date": first(e, "observationDate", "utcStart", "obsDate", "date", "startTime"),
                    "receiver": first(e, "receiver", "frontend"),
                    "freq": first(e, "centreFrequency", "centerFrequency", "frequency", "obsFreq"),
                    "bw": first(e, "bandwidth", "obsBandwidth"), "example": e})
    out.sort(key=lambda x: (x["offset_arcmin"] if x["offset_arcmin"] is not None else 99, x["prefix"]))
    print(f"\n{len(rows)} files in {len(out)} observations within {a.radius}' of {a.target}:\n")
    print(f"{'prefix':32} {'backend':8} {'source':16} {'project':8} {'date':20} {'off':>5} "
          f"{'files':>5} {'TB':>6} {'freq':>7}")
    for o in out:
        off = f"{o['offset_arcmin']:.1f}'" if o["offset_arcmin"] is not None else "?"
        print(f"{o['prefix'][:32]:32} {str(o['backend'])[:8]:8} {str(o['source'])[:16]:16} "
              f"{str(o['project'])[:8]:8} {str(o['date'])[:20]:20} {off:>5} {o['files']:5d} {o['TB']:6.2f} "
              f"{str(o['freq'])[:7]:>7}")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    json.dump(out, open(a.out, "w"), indent=1, default=str)
    print(f"\nsaved {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
